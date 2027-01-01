"""Check direct 19 to 8 intervals in each signed seed 1486 trial separately."""

from itertools import pairwise, product
from pathlib import Path
from runpy import run_path
import sys

T = run_path(str(Path(__file__).with_name("turnaround.py")))
Q = run_path(str(T["LAB"] / "question.py"))
EXAMPLE = (False, 0, 0, 0, 132)


def controls(w, origin):
    """Two possible translations on all books. No simulator dates."""
    ids, _, order = T["orders"](w, origin)
    issues = list(ids)
    target = {s: r for r, s in origin.items()}
    assert len(target) == len(origin)
    unit, steady = {}, {}
    for rank, j in enumerate(order):
        u, i = issues[j]
        unit[u, i] = 2 * rank
        steady[u, i] = steady.get((u, i - 1), 0) + 1
        if (u, i) in target:
            v, n = target[u, i]
            unit[v, n] = unit[u, i] + 1
            step = 6 if (u, v) == (19, 8) else 1
            steady[v, n] = max(steady.get((v, n - 1), 0) + step, steady[u, i] + 1)
    for d in unit, steady:
        assert all(d[r] > d[s] for r, s in origin.items())
        for u in w:
            assert all(d[u, i] > d[u, i - 1] for i in range(1, len(w[u])))
    return unit, steady


def trial(key, row):
    Q["verify"](row)
    w = dict(zip(Q["U"], map(bytes.fromhex, row[6]), strict=True))
    origin = T["pair"](w, key[0])
    unit, steady = controls(w, origin)
    tickets = sorted((i, j) for (v, j), (u, i) in origin.items() if (u, v) == (19, 8))
    assert len(tickets) == 160
    high, low, signs = [], [], []
    sample = []
    for k, ((s, x), (t, y)) in enumerate(pairwise(tickets), 1):
        # Zero-based indices. Read words after the start through the end.
        assert w[19][t - 2 : t + 1] == bytes([0, 1, 2])
        assert w[8][y] == 4 and x < y
        reply = t - s == 4
        z = x
        if reply:
            v, z = origin[19, t - 3]
            assert v == 8 and x < z < y and w[8][z] == 0
        else:
            assert t - s == 3 and y > x + 1
        word = w[8][z + 1 : y + 1]
        if key == EXAMPLE and k in (86, 87, 90):
            sample.append((k, t - 2, t + 1, z + 1, y + 1, reply, word.hex()))
        # Constant last-4 / 012 ratio is feasible over all 159 intervals.
        assert steady[19, t] - steady[19, t - 3] == 3
        assert steady[8, y] - steady[8, y - 1] == 6
        if reply and y > z + 1:
            continue
        (high if reply else low).append(k)
        signs.append(reply)
        a = unit[19, t] - unit[19, t - 3]
        b = unit[8, y] - unit[8, y - 1]
        assert b > a if reply else b < a
        if not reply:
            extra = steady[8, y - 1] - steady[8, x]
            jump = (steady[8, y] - steady[19, t]) - (steady[8, x] - steady[19, s])
            assert jump == extra + 3
    if key == EXAMPLE:
        assert sample == [
            (86, 301, 304, 258, 260, True, "0304"),
            (87, 304, 307, 260, 264, False, "01020304"),
            (90, 316, 319, 275, 277, True, "0304"),
        ]
    assert len(low) == 79
    return (
        sum(i != j for i, j in pairwise(signs)),
        sum(high[0] < k < high[-1] for k in low),
        sum(k > high[0] for k in low),
        sum(k < high[-1] for k in low),
    )


def check():
    rows = Q["records"]()
    assert set(rows) == set(
        product(
            (False, True), (0, 1, 4, 5, 9, 13, 15), (0, 1), (0, 1), (0, 122, 131, 132)
        )
    )
    assert len({tuple(r[6]) for r in rows.values()}) == 196
    counts = [trial(key, row) for key, row in rows.items()]
    assert tuple(map(min, zip(*counts, strict=True))) == (56, 27, 28, 77)
    print("224 trials, 196 distinct book sets. Both controls pass in each trial.")
    print("Minimum sign changes 56. Bracketed 27. Nondecreasing 28. Nonincreasing 77.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Pass --native to repeat the acquisition.")
    if "--native" in sys.argv:
        Q["native"]()
    check()
