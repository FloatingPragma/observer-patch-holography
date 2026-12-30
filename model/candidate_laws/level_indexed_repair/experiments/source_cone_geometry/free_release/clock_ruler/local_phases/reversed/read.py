"""Audit the reciprocal trials using only bilateral tickets, motor receipts and bids."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIT = run_path(str(HERE.parent / "fit.py"))
READ = FIT["READ"]
PREFIX = FIT["PREFIX"]
PROJECT = FIT["METRIC"]["project"]


def optical_constraints(shot, chart, edge):
    forms, extension = FIT["constraints"](shot, chart, *edge)
    legs_eliminated = PREFIX["eliminate"](PREFIX["eliminate"](forms, 4), 5)
    return [f[:4] for f in legs_eliminated], (forms, extension)


def reverse_units(reduced):
    # Physical H has period 1; the temporary caller R has period q and origin o.
    # With R temporarily normalized, the corresponding fitted parameters are
    # (1/q,-o/q,d/q). Multiply the inequalities by q>0 and clear denominators.
    out = []
    for c, q, o, d in reduced:
        scale = F(c).denominator
        out.append((q * scale, int(c * scale), -o * scale, d * scale))
    return out


def source_order(row, chart, edge, sources):
    """Compare recorded source activity with the identified reply's reception."""
    frames = [row]
    site, pairs, _ = PREFIX["streams"](frames, chart, edge)
    _, _, top, parents, _ = FIT["ORDER"]["clock_order"](frames, chart, edge)
    reply = next(
        t for t in FIT["METRIC"]["echo_tickets"](frames, chart, edge) if t[1] == edge[1]
    )
    arrival = pairs[reply]["receive"][0]
    before = {}
    for u in top:
        before[u] = set().union(*(before[v] | {v} for v in parents[u]))

    def relation(u):
        if u in before[arrival]:
            return "before"
        if arrival in before[u]:
            return "after"
        return "unordered"

    return {relation(u) for u in top if site[u][0] in sources}


def eligible(reverse, forward):
    assert reverse["sources"] == forward["sources"]
    rev = []
    fwd = []
    fwd_t = []
    for arm, trial in reverse["trials"].items():
        app = trial["continuation"]
        original = forward["trials"][arm]
        assert (trial["formation"], trial["opening_bids"]) == (
            original["formation"],
            original["opening_bids"],
        )
        for key, seat in app["series"].items():
            h, r, mh, mr = app["h"], seat["r"], app["mh"], seat["mr"]
            args = (r, h, mr, mh)
            shots = seat["shots"]
            words = {}
            marks = {}
            quiet = {}
            bracketed = {}
            for kind, item in shots.items():
                first = item["first"] or item["end"]
                end = item["end"]
                words[kind], marks[kind] = READ["inspect"](
                    first, reverse["roster"], *args
                )
                assert READ["inspect"](end, reverse["roster"], *args)[1] == marks[kind]
                quiet[kind] = all(
                    str(u) not in first["words"] for u in reverse["sources"]
                )
                assert quiet[kind] == (first["bids"] == trial["opening_bids"])
                current = {
                    motor: sum(e[0] == motor for e in first["ledger"])
                    for motor in first["motors"]
                }
                bracketed[kind] = bool(current) and all(
                    sum(e[0] == m for e in end["ledger"]) >= n + 3
                    for m, n in current.items()
                )
            assert not words["clock"] and marks["clock"] is None and quiet["clock"]
            assert len(shots["clock"]["end"]["ledger"]) == 66
            intact = words["bare"] == words["both"]
            assert intact == (key == "T1")
            assert quiet["bare"] == quiet["both"] == key.startswith("T")
            if key.startswith("T"):
                assert (
                    marks["both"] == (1, 1, 2, 2) and shots["bare"]["first"] is not None
                )
                assert (
                    bracketed["both"]
                    and shots["both"]["end"]["bids"] == trial["opening_bids"]
                )
                assert all(
                    str(u) not in shots["both"]["end"]["words"]
                    for u in reverse["sources"]
                )
            else:
                assert bool(shots["bare"]["first"]) == (arm == "C3")
                got = marks["both"]
                if arm == "C3" or (arm == "direct" and key == "X0"):
                    at = 5 if arm == "C3" and key == "X0" else 11
                    assert got == (1, 1, at, at)
                else:
                    assert got is None
            if key.startswith("X"):
                for mode in ("bare", "both"):
                    first = shots[mode]["first"]
                    if first is not None:
                        expected = {"unordered"}
                        if mode == "both" and key == "X1":
                            expected = {"before", "unordered"}
                        if mode == "both" and arm == "direct":
                            expected = {"before"}
                        assert (
                            source_order(
                                first, reverse["roster"], (r, h), reverse["sources"]
                            )
                            == expected
                        )
            if key == "T1":
                reduced, (forms, (top, parents, dates)) = optical_constraints(
                    shots["both"]["end"], reverse["roster"], args
                )
                rev.extend(reverse_units(reduced))
                # Both clocks normalized equally in this particular witness.
                candidate = (1, 1, 0, F(1, 8), F(25, 16), F(41, 16))
                assert all(
                    sum(x * y for x, y in zip(row, candidate, strict=True)) > 0
                    for row in forms
                )
                fixed = {
                    v: sum(x * y for x, y in zip(row, candidate, strict=True))
                    for v, row in dates.items()
                }
                FIT["ORDER"]["extend_dates"](top, parents, fixed)
            if key != "T0":
                fw = original["continuation"]["series"][key]
                assert (fw["r"], fw["mr"]) == (r, mr)
                reduced, _ = optical_constraints(
                    fw["shots"]["bracket"], forward["roster"], (h, r, mh, mr)
                )
                fwd.extend(reduced)
                if key == "T1":
                    fwd_t.extend(reduced)
            print(
                arm,
                key,
                "dates",
                marks["both"],
                "unchanged science",
                intact,
                "source silent",
                quiet["both"],
            )
    return fwd, fwd_t, rev


def main():
    backward = READ["load"](HERE / "books.json.gz")
    forward = READ["load"](HERE.parent / "bracket.json.gz")
    assert set(backward) == set(forward) == {"14", "18"}
    assert forward["14"] == forward["18"] and backward["14"] == backward["18"]
    for width in ("14", "18"):
        fwd, fwd_t, rev = eligible(backward[width], forward[width])
        trial = (1, F(3, 5), F(6, 5), F(2, 5))
        assert all(sum(a * b for a, b in zip(f, trial, strict=True)) > 0 for f in fwd)
        assert F(6, 5) + F(3, 5) + F(2, 5) > 2
        assert any(sum(a * b for a, b in zip(f, trial, strict=True)) <= 0 for f in rev)
        groups = (
            (fwd, [(F(1, 3), 2), (-3, 2), (0, 1)]),
            (fwd_t + rev, [(F(1, 3), 3), (-5, F(5, 3)), (0, 1)]),
            (fwd + rev, [(F(1, 2), 2), (-3, F(3, 2)), (0, 1)]),
        )
        for group, expected in groups:
            reduced = PREFIX["reduce_forms"](group)
            assert [PROJECT(reduced, i) for i in (1, 2, 3)] == expected
        print(width, "both directions on T, plus forward X", groups[-1][1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
