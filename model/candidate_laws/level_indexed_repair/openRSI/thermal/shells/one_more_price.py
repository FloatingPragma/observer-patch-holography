"""A fourteenth price at 40 restores the eight square-root periods. See ONE_MORE_PRICE.md."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = 10**9
PRICES = (
    912471,
    13776949,
    9397098,
    14845392,
    912471,
    7929997,
    912471,
    10734571,
    912471,
    5292321,
    6073299,
    18842483,
    10631481,
    912471,
)
OFFSETS = (2321127, 9171, 9171, 6460357, 6460357, 6460357, 6460357, 1327505)
CHANGE = (3, 4, 6, 7, 12)
INVERSE = (
    (0, -646, 908, -266, 18),
    (0, 2, -388, 382, 18),
    (0, 2, 260, -266, 18),
    (0, 286, -404, 194, -18),
    (648, -1010, 244, 194, -18),
)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def trial(six, transfer, row, R, offset, r):
    start = row[1]
    laps = row[2:]
    horizon = len(laps)
    assert start == [121, 122] and horizon == (104 if R != 153 else 6)
    assert all(tuple(map(len, marks)) == (198, R) for _, marks, *_ in laps)
    f, g = (
        [0] + [v - start[1 - side] for _, m, *_ in laps for v in m[side]]
        for side in (0, 1)
    )
    slots = transfer["slots"](six, g)
    memory = six["SEED"]
    word = []
    for i in range(2, len(g)):
        word.append(13 if i % 3 == 0 and memory == "110110" else slots[i][0])
        memory = memory[1:] + str(int(g[i] > g[i - 1]))
    assert word == word[:R] * (horizon - 1) + word[: R - 1]
    counts = [word[:R].count(k) for k in range(14)]
    if r in (3, 6):
        assert word[5] == 6 and word[6] == (8 if r == 3 else 9)
        num = PRICES[6]
        den = PRICES[word[6]]
        lo, hi = (4999, 5001) if word[6] == 8 else (1470, 1471)
        assert (
            Q(lo, 10000)
            < Q(num - 120, num - 120 + den)
            < Q(num + 120, num + 120 + den)
            < Q(hi, 10000)
        )
    assert counts[13] == (9 if R == 153 else 3)
    t = isqrt(N * N * R // 150)
    assert 150 * t * t <= N * N * R < 150 * (t + 1) ** 2
    assert t + 1 - 30 < dot(counts, PRICES) < t + 30
    a = [None, Q(0)]
    unit = Q(912471, N)
    prices = (Q(1, 66) - 2 * unit, unit, unit)
    assert min(prices) > 0 and sum(prices) * 66 == 1
    for i in range(2, 199):
        a.append(a[-1] + prices[i % 3])
    b = [None, offset]
    for j in word[: R - 1]:
        b.append(b[-1] + PRICES[j])

    def al(i):
        return t * a[i]

    def ah(i):
        return (t + 1) * a[i]

    def bl(j):
        return b[j] - 120 * (j - 1)

    def bh(j):
        return b[j] + 120 * (j - 1)

    slack = 850000
    for h in range(horizon):
        for i in range(1, 199):
            j = f[h * 198 + i] - h * R
            if j > 0:
                assert al(i) - bh(j) > slack
        for j in range(1, R + 1):
            i = g[h * R + j] - h * 198
            if i > 0:
                assert bl(j) - ah(i) > slack
    assert max(ah(198), bh(R)) + slack < min(t, t + offset)
    return counts


def verify(directory=HERE):
    s = run_path(str(directory / "six_cuts.py"))
    six = run_path(str(directory / "six_bits.py"))
    transfer = run_path(str(HERE / "transfer_eight.py"))
    panels = s["READ"](directory / "six_cuts.json.gz", s["DIGEST"])
    long = s["READ"](directory / "seven.json.gz", s["S"]["DIGEST"])
    for rev, (key, *rows) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        head, *full = long[int(rev)]
        assert key == head and len(full) == 7
        matrix = []
        for r, R in enumerate((150, 147, 147, 144, 144, 144, 144, 153)):
            row = rows[r]
            if r < 7:
                assert tuple(row[0]) == sorted(s["S"]["allocations"]())[r]
            else:
                assert row[0] == [520, 381, 96, 6, 3, 34]
            assert s["verify"](row, rev) == (198, R)
            if r < 7:
                longer = full[r][0]
                assert longer[:2] == row[:2]
                assert all(
                    a[:2] == b for a, b in zip(row[2:], longer[2:8], strict=True)
                )
                row = longer
            matrix.append(trial(six, transfer, row, R, OFFSETS[r], r))
        assert matrix[1] == matrix[2] and matrix[3] == matrix[4] == matrix[5]
        for i, j in enumerate((0, 1, 3, 6, 7)):
            v = [matrix[j][k] for k in CHANGE]
            assert [dot(v, w) for w in zip(*INVERSE)] == [
                648 * (i == k) for k in range(5)
            ]
        assert all(sum(map(abs, w)) < 4 * 648 for w in INVERSE)
        assert min(PRICES) > 120
        print("Reversed", rev, "eight square-root targets and all cuts pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
