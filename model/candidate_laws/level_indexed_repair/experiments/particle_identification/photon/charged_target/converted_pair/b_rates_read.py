"""Score equal-dose rate comparisons without adopting signed outlet gains."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "opened_x_read.py"))
B, D, X, N, T = (BASE[k] for k in ("B", "D", "X", "N", "T"))
L, R = BASE["NX"]
peers, priced = BASE["peers"], BASE["PRICED"]
CORES = {
    "local": ((B, D, X), 21, F(1, 3), F(8, 3)),
    "line": ((T, B, D, X, R), 144, F(3, 8), F(21, 8)),
    "branch": ((T, B, D, X, R, N), 368, F(3, 8), F(55, 24)),
}


def read(row, core, dose):
    sinks = {v for u in core for v in peers(u)} - set(core)
    initial, final = (priced(row[k], set(core)) for k in ("opening", "final"))
    sent, got = Counter(), Counter()
    slot = {(v, BASE["SLOT"](u, v)): u for u in core for v in peers(u)}
    assert (
        set(map(int, row["internal"])) == set(core)
        and set(map(int, row["exits"])) == sinks
    )
    for u, (stock, door) in initial.items():
        assert stock == 1
        stock += dose.count(u)
        for word in bytes.fromhex(row["internal"][str(u)]):
            if word < 3:
                assert stock >= 2 and word == door
                sent[u, peers(u)[door]] += 1
                door = (door + 1) % 3
                stock -= 1
            else:
                got[slot[u, word], u] += 1
                stock += 1
        assert (stock, door) == final[u]
    for v in sinks:
        for word in bytes.fromhex(row["exits"][str(v)]):
            got[slot[v, word], v] += 1
    assert got == sent
    return sent


def cone(counts, lower, high):
    # With common nonnegative weights the ratio pair is a convex combination
    # of these outlet points, using each outlet's D count in the denominator.
    corners = {(lower, lower), (lower, high), (high, lower)}
    points = set()
    for edge, d in counts["D"].items():
        b, x = counts["B"][edge], counts["X"][edge]
        assert d > 0
        points.add((F(b, d), F(x, d)))
    assert points == corners


def backgrounds(counts):
    # Two apparent charge-squared spectra obtained by subtracting a fitted
    # common background from real, nonnegative counts. The no-dose arm is zero.
    def rates(left, top):
        return {
            k: sum((left * (v == L) + top * (v == T)) * n for (_, v), n in bins.items())
            for k, bins in counts.items()
        }

    assert rates(38, 11) == {"B": 126, "D": 147, "X": 315}
    assert rates(22, 7) == {"B": 78, "D": 87, "X": 183}
    for gains, offset, half in [((38, 11), 126, 0), ((22, 7), 75, F(1, 4))]:
        b, d, x = (rates(*gains)[k] - offset for k in ("B", "D", "X"))
        assert F(b, d) == half and F(x, d) == 9


def three_copies(counts):
    # Independent copies, each sampled uniformly over its 21 paid outputs.
    # This is a conditional product-of-counts control, not another acquisition.
    accept = {L: 968, N: 39, T: 23}
    scores = {}
    for k, events in counts.items():
        by_receiver = Counter()
        for (_, v), n in events.items():
            by_receiver[v] += n
        assert sum(by_receiver.values()) == 21
        scores[k] = sum(w * by_receiver[v] ** 3 for v, w in accept.items())
    assert scores == {"B": 13797, "D": 55188, "X": 496692}
    assert 4 * scores["B"] == scores["D"] and scores["X"] == 9 * scores["D"]


def verify(data):
    expected = {
        f"{turn}/{case}/{key}"
        for turn in (-1, 1)
        for case in ("flight", "last", "blank")
        for key in CORES
    }
    assert set(data) == expected
    for name, rows in data.items():
        core, dose, lower, high = CORES[name.split("/")[-1]]
        neighbours = [v for v in peers(D) if v in core]
        menu = {
            "idle": [],
            "threeD": [D] * 3,
            "neighbours": neighbours,
            "B": [B] * dose,
            "D": [D] * dose,
            "X": [X] * dose,
        }
        assert set(rows) == set(menu)
        assert all(r["opening"] == rows["idle"]["opening"] for r in rows.values())
        events = {k: read(rows[k], core, v) for k, v in menu.items()}
        assert not events["idle"]
        assert rows["threeD"]["final"] == rows["neighbours"]["final"]
        assert events["threeD"] == events["neighbours"] + Counter(
            (D, v) for v in peers(D)
        )
        counts = {}
        for k in ("B", "D", "X"):
            assert rows[k]["opening"] == rows[k]["final"]
            counts[k] = {e: n for e, n in events[k].items() if e[1] not in core}
            assert sum(counts[k].values()) == dose
        assert counts["B"].keys() == counts["D"].keys() == counts["X"].keys()
        cone(counts, lower, high)
        if dose == 21:
            backgrounds(counts)
            three_copies(counts)
    print(
        "All 18 mounted comparisons agree. Maximum positive X/D on the three outlet panels: 8/3, 21/8, 55/24."
    )
    print(
        "Zero-dose gates were silent. Two fitted background offsets imitate different squared charge assignments."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(BASE["load"](HERE / "b_rates.json.gz"))
