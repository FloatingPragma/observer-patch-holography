"""Date each gap before its ending receipt. See SIX_BITS.md."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "seven.py"))
SEED = "111011"
SPECIAL = "010111"
UNIT = 10**9
A = Q(172439, UNIT)
LEFT = (Q(1, 66) - 2 * A, A, A)


def table(one, y, z):
    # Linear forms in 1, sqrt(147/150), sqrt(144/150).
    a, b, f, g, w, h, i = [
        n * one / UNIT
        for n in (172439, 5326483, 11523687, 9577651, 4981718, 13394233, 19026838)
    ]
    c = b + g - w
    d = 2 * b + a + 2 * g - w - y + z
    e = (
        z - 34 * a - 9 * b - 6 * c - 4 * d - 9 * f - 2 * g - 3 * w - 36 * h - 7 * i
    ) / 34
    return (a, b, c, d, a, e, a, f, g, w, h, i, f + one - 2 * y + z)


def bounds(r):
    scale = 10**12
    n = isqrt(scale**2 * r // 150)
    lo, hi = Q(n, scale), Q(n + 1, scale)
    assert lo**2 <= Q(r, 150) < hi**2
    return lo, hi


ROOTS = [bounds(r) for r in (150, 147, 144)]
BASIS = [tuple(Q(j == k) for j in range(3)) for k in range(3)]
COEFF = list(zip(*(table(*row) for row in BASIS), strict=True))
EPS = Q(1, 6000)


def enclose(v):
    pairs = [sorted((x * lo, x * hi)) for x, (lo, hi) in zip(v, ROOTS, strict=True)]
    return tuple(map(sum, zip(*pairs, strict=True)))


def schedule(marks):
    memory = SEED
    word = []
    for i in range(2, len(marks) + 1):
        phase = i % 3
        slot = (
            12 if phase == 1 and memory == SPECIAL else 4 * phase + int(memory[-2:], 2)
        )
        word.append((phase, memory, slot))
        if phase == 1:
            assert (slot == 12) == (memory[0] + memory[2] + memory[5] == "001")
        advance = marks[i - 1] - marks[i - 2]
        assert advance in (0, 3)
        memory = memory[1:] + str(int(advance == 3))
    return word


def prefix(steps):
    dates = [None, (0, 0)]
    for lo, hi in steps:
        assert hi >= lo > EPS
        a, b = dates[-1]
        dates.append((a + lo, b + hi))
    return dates


def check_trial(row, n):
    (grants, start, *laps), _ = row
    r = S["allocations"]()[tuple(grants)]
    assert start == [121, 122] and len(laps) == 104
    assert r == (150 if n == 1 else 147 if n <= 3 else 144)
    assert all(tuple(map(len, w)) == (198, r) for _, w in laps)
    full = schedule([v for _, w in laps for v in w[1]])
    word = full[:r]
    assert full == word * 103 + word[:-1]
    assert [i for i, (_, _, j) in enumerate(word, 2) if j == 12] == (
        [25] if n == 1 else []
    )
    # Exact period equality precludes drift over the 103 intervals.
    idx = (150 - r) // 3
    assert (
        tuple(map(sum, zip(*(COEFF[j] for _, _, j in word), strict=True))) == BASIS[idx]
    )
    assert sum(LEFT) * 66 == 1
    # Work in units at 40, multiplying 19's local dates by sqrt(r/150).
    left = prefix(
        [
            (LEFT[i % 3] * ROOTS[idx][0], LEFT[i % 3] * ROOTS[idx][1])
            for i in range(2, 200)
        ]
    )
    right = prefix([enclose(COEFF[k]) for _, _, k in word])
    assert min(left[-1][0], right[-1][0]) > max(left[-2][1], right[-2][1]) + EPS
    for t, (_, w) in enumerate(laps):
        for side, (own, peer, offset) in enumerate(
            [(left, right, 122 + t * r), (right, left, 121 + t * 198)]
        ):
            for j, mark in enumerate(w[side], 1):
                # Earlier marks are covered by the checked clearance order.
                if mark > offset:
                    assert 0 < mark - offset < len(peer) - 1
                    assert own[j][0] > peer[mark - offset][1] + EPS
    return word


def check():
    data = S["S"]["T"]["READ"](HERE / "seven.json.gz", S["DIGEST"])
    for rev, (key, *rows) in zip((False, True), data, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(rows) == 7
        words = [check_trial(row, i) for i, row in enumerate(rows, 1)]
        for length in range(1, 6):
            x, y, z = [
                Counter((phase, memory[-length:]) for phase, memory, _ in words[i])
                for i in (0, 1, 3)
            ]
            assert x + z == y + y
        assert words[3][:6] == words[6][:6]
        # With both recipes fixed, the fractional dates can be tested at 40 alone.
        assert tuple(words[3][j][2] for j in (5, 6)) == (6, 8)
        assert tuple(words[6][j][2] for j in (5, 6)) == (6, 9)
        assert Q(17, 1000) < A / (A + enclose(COEFF[8])[1]) < Q(18, 1000)
        e_lo, e_hi = enclose(COEFF[9])
        assert Q(33, 1000) < A / (A + e_hi) < A / (A + e_lo) < Q(34, 1000)
        # Substituting f for the exceptional price on row 1 misses by > 0.0001.
        assert enclose(COEFF[7])[0] - enclose(COEFF[12])[1] > Q(1, 10000)
        assert Q(147, 150) > (1 + Q(144, 150) + 2 * ROOTS[2][1]) / 4
        print(
            "Reversed",
            rev,
            "all 7 x 104 purchases, delivered marks and clearance orders fit.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
