"""Two intervals trade places on one recorded grant. See OPPOSITE_CUTS.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Prices per phase at zero advance, extra prices by advance and a single exception.
BASE = ((8054, 6240, 12551), (235, 3432, 6858))
EXTRA = ({0: 0, 2: 0, 3: 2698, 6: 4252}, {0: 0, 3: 8880})
# Nonadditive exception for 19 at phase 0, advance zero. At jump 3 the price is 10752.
CHANGE = -832


def clock(m, side):
    t = [None, (7170, 0)[side]]
    for j in range(2, len(m)):
        d = m[j] - m[j - 1]
        cost = BASE[side][j % 3] + EXTRA[side][d]
        if side == 0 and (j % 3, d) == (0, 0):
            cost += CHANGE
        assert cost > 0
        t.append(t[-1] + cost)
    return t


def histogram(m, i, j):
    return Counter((k % 3, m[k] - m[k - 1]) for k in range(i + 1, j + 1))


def cuts(row, rev):
    grant, start, *laps = row
    assert grant == [3, 3, 10, 1037] and start == [121, 122] and len(laps) == 104
    f, g = [[0] + [z - start[1 - i] for _, w in laps for z in w[i]] for i in (0, 1)]
    a, b = clock(f, 0), clock(g, 1)
    # Match the alternating issue phases without resetting at cuts.
    for slot, word in [(0, [3, 1, 3, 2, 3, 0]), (-1, [3, 2, 3, 0, 3, 1])]:
        book = b"".join(bytes.fromhex(w[slot]) for w, _ in laps)
        assert book == bytes(word) * (len(book) // 6)
        assert len(book) == 2 * (len((f, g)[slot]) - 1)
    assert len(f) == 10021 and len(g) == 22429
    margins = [a[i] - b[j] for i, j in enumerate(f) if j > 0]
    margins.extend(b[j] - a[i] for j, i in enumerate(g) if i > 0)
    t = u = 0
    ends = {}
    for h, (_, w) in enumerate(laps[:-1], 1):
        t += len(w[0])
        u += len(w[1])
        margins.extend([a[t + 1] - b[u], b[u + 1] - a[t]])
        ends[h] = (t, u)
    assert min(margins) > 0
    assert [ends[h] for h in (2, 28, 58, 84)] == [
        (192, 432),
        (2698, 6038),
        (5589, 12508),
        (8093, 18116),
    ]
    # Intervals at 19 and 40, ordered as in the note.
    x, y = [
        [histogram(m, i, j) for m, i, j in pairs]
        for pairs in [
            [(f, 193, 2698), (g, 432, 6039)],
            [(f, 5589, 8094), (g, 12509, 18116)],
        ]
    ]
    for i, (total, advances, changes) in enumerate(
        [
            (2505, (686, 1769, 50), {(0, 3): 3, (1, 6): -1, (2, 3): -3, (2, 6): 1}),
            (5607, (4772, 835, 0), {(0, 3): -2, (1, 3): -1, (2, 3): 3}),
        ]
    ):
        for hist in (x[i], y[i]):
            assert sum(hist.values()) == total
            assert [
                sum(v for (j, _), v in hist.items() if j == r) for r in range(3)
            ] == [total // 3] * 3
            assert (
                tuple(sum(v for (_, d), v in hist.items() if d == r) for r in (0, 3, 6))
                == advances
            )
        delta = {k: y[i][k] - x[i][k] for k in x[i].keys() | y[i].keys()}
        assert {k: v for k, v in delta.items() if k[1] and v} == changes
    A = (a[2698] - a[193], b[6039] - b[432])
    B = (a[8094] - a[5589], b[18116] - b[12509])
    assert A[0] < A[1] == B[1] < B[0] and B[0] - A[0] == -3 * CHANGE
    print("Reversed", rev, "minimum margin", min(margins), "first", A, "second", B)


def check():
    c = run_path(str(HERE / "cycles.py"))
    panel = c["panel"]()
    assert [key for key, *_ in panel] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    for key, *rows in panel:
        cuts(rows[1], key[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
