"""Read the held product on exterior receipts only; calibrate the drive at its three neighbours."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
B, INNER, J, D, N, X, Y, Z, K, T, SMALL, LARGE = (
    R[k]
    for k in ("B", "INNER", "J", "D", "N", "X", "Y", "Z", "K", "T", "SMALL", "LARGE")
)
FIRST = "Before payment"


def reference(field):
    """Only the three neighbours' issue books enter this local field reading."""
    turns = {}
    for u in (INNER, J, N):
        counts = []
        for source in ("C", "reference"):
            pages = bytes.fromhex(field["arms"][source]["book"][str(u)])
            doors = Counter(mark for mark in pages if mark < 3)
            assert set(doors) == {0, 1, 2} and len(set(doors.values())) == 1
            counts.append(doors[0])
        turns[u] = counts[0] - counts[1]
    assert turns == {INNER: -4, J: 0, N: 1}
    return F(sum(turns.values()), 3)


def exterior(book, exits):
    """Clocked incoming marks from the seven receivers. Worker pages are unnecessary."""
    out = Counter()
    for u in exits:
        receipts = bytes.fromhex(book.get(str(u), ""))
        assert all(3 <= tag < 6 for tag in receipts)
        if receipts:
            out[u] = len(receipts)
    return out


def paid_field(old, field, chart, initial):
    h0 = reference(field)
    expected = [
        2 * b - 3 * a
        for a, b in zip(R["EXPECTED"]["A"], R["EXPECTED"]["B"], strict=True)
    ]
    big = {}
    for name, arm in field["arms"].items():
        big[name] = R["clear"](
            arm["book"], chart, field["initial"], arm["final"], arm["grants"]
        )
        assert arm["final"] == field["initial"] and sum(arm["grants"].values()) == 2600
        assert all(str(u) not in arm["grants"] for u in (B, INNER, J, X, Y, Z))
    h = R["local_turns"](big["C"], big["reference"], chart, LARGE, 1)
    assert [h[u] for u in LARGE] == expected and h[D] == h[N] == 1
    cal = R["audit"](old, chart)
    R["clear"](
        old["warm"], chart, initial, old["initial"], dict.fromkeys(map(str, SMALL), 3)
    )
    for sign, side in ((1, "+"), (-1, "-")):
        due = {
            str(u): 141 * sign * w
            for u, w in zip((INNER, J, D, N), (-12, 1, 7, 4), strict=True)
            if sign * w > 0
        }
        assert (
            old["trials"][side]["grants"] == due
            and old["trials"][side]["final"] == old["initial"]
        )
    k = R["local_turns"](cal["+"], cal["-"], chart, SMALL, 141)
    assert all(k[u] == h[u] for u in SMALL)
    return h0, k


def check(data, old, chart):
    positions = R["positions"]
    targets = positions(data["first"], chart)
    starts = {"caught": targets, "double": targets}
    assert (
        len(data["trials"]) == 47
        and data["capture"] == old["small"]["caught"]["capture"]
    )
    field, h = paid_field(data["power"], data["field"], chart, data["first"])
    exits = {v for u in SMALL for v in chart[u][0]} - set(SMALL)
    weights = dict.fromkeys(exits, 0) | {X: -12, Y: 1, T: 7, K: 4}
    expected = {X: 9, Y: 8, Z: 8, T: 3, 32674313: 3, K: 8, 32674332: 8}
    total = {k: Counter() for k in ("caught", "double", "withdrawn", "fresh")}
    all_phases = set()
    for i, shot in enumerate(data["trials"]):
        assert set(shot) == set(total) | ({"restored"} if i == 0 else set())
        for name, sale in shot.items():
            qty = 2 if name == "double" else int(name != "withdrawn")
            begin, end = (
                positions(sale["before"], chart),
                positions(sale["after"], chart),
            )
            # Validate paid commissioning from the original matched doors: each
            # purchased turn is funded/parked separately by the experimenting lab.
            steered = R["PRE"]["paid"](sale["steering"], chart)
            for u in SMALL:
                direction = targets[u][1]
                for mark in bytes.fromhex(sale["steering"].get(str(u), "")):
                    if mark < 3:
                        assert mark == direction
                        direction = (direction + 1) % 3
                assert direction == begin[u][1]
            assert sum(steered.values()) <= 2 * len(SMALL)
            assert starts["double" if name == "double" else "caught"] == begin
            science = R["clear"](
                sale["paid"], chart, sale["before"], sale["after"], {str(B): qty}
            )
            receipts = exterior(sale["paid"], exits)
            assert (
                sum(receipts.values())
                == qty
                == sum(n for (_, v), n in science.items() if v in exits)
            )
            if name == "restored":
                assert sale == shot["caught"]
                continue
            total[name].update(receipts)
            current = sum(weights[u] * n for u, n in receipts.items())
            for u in SMALL:
                offsets = [h[u] - (h | weights)[v] for v in chart[u][0]]
                current += sum(offsets[: end[u][1]]) - sum(offsets[: begin[u][1]])
            assert current == qty * field
        assert shot["fresh"] == shot["caught"] and shot["withdrawn"]["paid"] == {}
        phase = tuple(v[1] for v in starts["caught"].values())
        assert phase not in all_phases
        all_phases.add(phase)
        starts = {
            name: positions(shot[name]["after"], chart) for name in ("caught", "double")
        }
        if i == 45:
            assert all(v != targets for v in starts.values())
    assert starts == {"caught": targets, "double": targets} and len(all_phases) == 47
    assert total["caught"] == total["fresh"] == expected and total["withdrawn"] == {}
    assert total["double"] == {u: 2 * n for u, n in expected.items()}
    signed = {k: sum(n * weights[u] for u, n in v.items()) for k, v in total.items()}
    assert signed == {"caught": -47, "fresh": -47, "withdrawn": 0, "double": -94}
    assert (
        field == -1
        and F(signed["caught"], 47) / field == 1
        and F(signed["double"], 47) / field == 2
    )


def blind():
    """Separate projected packets. Neither decoder receives a B page, door or calibration."""
    exits = (X, Y, Z, T, 32674313, K, 32674332)
    signed_weights = {X: -12, Y: 1, T: 7, K: 4}
    for row in R["load"](HERE / "neighbours.json.gz").values():
        field_packet = {
            "arms": {
                arm: {
                    "book": {
                        str(u): row["field"]["arms"][arm]["book"][str(u)]
                        for u in (INNER, J, N)
                    }
                }
                for arm in ("C", "reference")
            }
        }
        scale = reference(field_packet)
        for name, qty in (("caught", 1), ("fresh", 1), ("withdrawn", 0), ("double", 2)):
            signed = 0
            for trial in row["trials"]:
                reports = {str(u): trial[name]["paid"].get(str(u), "") for u in exits}
                signed += sum(
                    signed_weights.get(u, 0) * n
                    for u, n in exterior(reports, exits).items()
                )
            assert F(signed, 47) / scale == qty
    print(
        "Three local issuer books and seven exterior receiver books alone give +1,+1,0,+2."
    )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = R["load"](HERE / "books.json.gz")
    new = R["load"](HERE / "neighbours.json.gz")
    assert (
        set(old)
        == set(new)
        == {f"{w}/{p}/{s}" for w in (3, 5) for p in (0, 1) for s in (0, 1)}
    )
    for k, row in new.items():
        check(row, old[k], {int(u): v for u, v in old[k]["charts"].items()})
    print(
        "Three unfunded neighbours give (-4 + 0 + 1)/3 = -1. Both reference stations give +1."
    )
    print(
        "Without using B's pages, 47 true/fresh/parked/mixed double trials give -47/-47/0/-94."
    )
    print("All 47 phase settings and all eight operating controls verify.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--blind"] and __debug__:
        blind()
    elif not sys.argv[1:]:
        main()
        blind()
    else:
        raise SystemExit(
            "Use no arguments for a full audit or --blind for the projected books."
        )
