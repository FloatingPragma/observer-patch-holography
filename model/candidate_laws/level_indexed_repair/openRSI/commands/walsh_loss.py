"""Exact tests for a lossy four-label witness with unrestricted classical records."""

from fractions import Fraction as Q
from math import factorial
from itertools import combinations, permutations, product

D = range(4)
IJ = tuple(product(D, repeat=2))
PAIRS = tuple(combinations(D, 2))


def char(i, j):
    return (-1) ** ((i & j).bit_count())


def outer(v):
    return tuple(x * y for x, y in product(v, repeat=2))


def basis(k, i):
    return tuple(Q(j == i) if not k else Q(char(j, i), 2) for j in D)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def geometry():
    # Classify all choices of two active labels per basis.
    overlap = {}
    for left, right in product(PAIRS, repeat=2):
        a, b = left
        i, j = right
        det = char(a, i) * char(b, j) - char(b, i) * char(a, j)
        overlap[left, right] = int(det != 0)
        assert (abs(det), abs(sum(char(a, t) * char(b, t) for t in right))) in (
            (0, 2),
            (2, 0),
        )
    assert sum(overlap.values()) == 24
    for pair in PAIRS:
        for i in D:
            assert any(not overlap[pair, B] and i in B for B in PAIRS)
            assert any(not overlap[B, pair] and i in B for B in PAIRS)
    # For the three active labels, the fourth coordinate pairs with a retained
    # one in the projection of any two Walsh labels.
    for i, j in PAIRS:
        for u in D:
            partners = [
                v for v in D if char(u, i) * char(u, j) == char(v, i) * char(v, j)
            ]
            assert len(partners) == 2 and u in partners
    # (1+4x/9)(1+x/3)(1-x) decreases on 0..1/7.
    x = Q(1, 7)
    assert Q(4, 3) * (1 + 4 * x / 9) * (1 + x / 3) * (1 - x) > Q(5, 4)
    assert Q(7, 4) + 1 + Q(3, 2) + 2 * Q(5, 4) < 7 and Q(5, 4) ** 2 > Q(3, 2)
    assert Q(3, 14) > Q(1, 6) and Q(1, 2) > Q(2, 3) ** 2


def cost_extension():
    # Failure of the compressed inverse test in WALSH_SIX.md.
    x = Q(1, 6)
    a = Q(251, 200)
    assert Q(4, 3) * (1 + 4 * x / 9) * (1 + x / 3) * (1 - x) > a
    # L/k >= (1+x/3)(1-x), where x=1/k; use the worst x.
    ratio = (1 + x / 3) * (1 - x)
    assert (1 + 3 * x * x / (4 * ratio)) / (4 * ratio) < Q(3, 10)
    assert Q(2, 5) * x / (2 * ratio) < Q(1, 25)
    assert (3 - a) + Q(2, 25) ** 2 / (1 - Q(3, 10)) < 6 * (1 - Q(7072, 10000))
    assert Q(7072, 10000) ** 2 > Q(1, 2)
    assert 6 - 2 * a + 4 * Q(3, 25) ** 2 / (1 - 2 * Q(3, 10)) < 6 * Q(61, 100)
    # With three rows, either of two Walsh columns sees both relative signs.
    for pair in PAIRS:
        for rows in combinations(D, 3):
            for i in rows:
                assert any(
                    sum(char(i, t) * char(j, t) for t in pair) == 0 for j in rows
                )
    # A and B are the two active triples. Check all choices of the two
    # failed label tests by positive pivots in rational elimination.
    triples = list(combinations(D, 3))
    count = 0
    for left, right in product(triples, repeat=2):
        for i, j in product(left, right):
            terms = [
                outer(basis(k, v))
                for k, labels in enumerate((left + (i, i), right + (j, j)))
                for v in labels
            ]
            M = [
                [sum(p[4 * u + v] for p in terms) - Q(61, 100) * (u == v) for v in D]
                for u in D
            ]
            for k in D:
                assert M[k][k] > 0
                for u in range(k + 1, 4):
                    for v in range(k + 1, 4):
                        M[u][v] -= M[u][k] * M[k][v] / M[k][k]
            count += 1
    assert count == 144
    # r_6=(18-sqrt(304))/10 and s_6=(sqrt(304)-12)/8.
    lo, hi = Q(17435595774, 10**9), Q(17435595775, 10**9)
    assert lo**2 < 304 < hi**2
    for root in (lo, hi):
        r = (18 - root) / 10
        rate = 2 * (1 + r * r) / (3 * (1 + r * r) - 2 * r)
        visibility = 1 - 4 * r * r / (3 * (1 + r * r))
        assert Q(".6926460") < rate < Q(".6926461")
        assert Q(".9957661") < visibility < Q(".9957662")
        assert Q(".9287665") < 1 - 4 * (1 - (root - 12) / 8) / 18 < Q(".9287666")
    # A probability point missed by the old family.
    eta, w = Q(6921, 10000), Q(21, 10000)
    assert eta - 6 * w > (hi - 12) / 8
    assert (8 * (eta - 7 * w) + 15) ** 2 < 417
    r7 = Q(49, 1000)
    assert (1 - r7 * r7) / (3 * r7 - r7 * r7) < 7
    assert 2 * r7 * r7 / (3 * (1 + r7 * r7) - 2 * r7) < w
    print("144 triple comparisons, the six endpoint and the separating score pass.")


def rotate(matrix, perm, shift, phase):
    # U has a single nonzero entry in column i, at row perm[i] XOR shift.
    new = [Q(0)] * 16
    for i, j in IJ:
        new[4 * (perm[i] ^ shift) + (perm[j] ^ shift)] = (
            char(i ^ j, phase) * matrix[4 * i + j]
        )
    return new


def standard_branch(r):
    # r is tan(delta). The sign of the second term distinguishes each label.
    den = 3 * (1 + r * r) - 2 * r
    rate = 2 * (1 + r * r) / den
    wrong = 2 * r * r / den
    s = rate
    if r:
        k = (1 - r * r) / (3 * r - r * r)
        assert k >= Q(23, 4)
        s -= k * wrong
        assert 2 * s * s + (3 * k / 2 - 3) * s + 1 - k == 0 and 2 * s > Q(4, 3)
        assert (1 - r) / (1 + r) == 1 - 2 * (1 - s) / k
    c, a, b, d = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]
    blocks = {}
    for setting, v in enumerate((a, b)):
        for i in D:
            vec = [
                (1 + r) * x + (-1) ** i * (1 - r) * y for x, y in zip(c, v, strict=True)
            ]
            if i >= 2:
                vec = [0] * 4
            label = (0, 2, 1, 3)[i] if setting else i
            blocks[setting, label] = tuple(t / (4 * den) for t in outer(vec))
        # Complete the measurement to one rank-three T, with explicit loss.
        blocks[setting, 4] = tuple(
            t * (1 - r) ** 2 / (2 * den) for t in outer(b if not setting else a)
        )
    totals = [
        tuple(sum(blocks[h, i][m] for i in range(5)) for m in range(16))
        for h in range(2)
    ]
    assert totals[0] == totals[1]
    assert sum(totals[0][5 * i] for i in D) == 1
    assert all(sum(totals[0][4 * i + j] * d[j] for j in D) == 0 for i in D)
    return rate, wrong, blocks


def twirl(r):
    rate, wrong, blocks = standard_branch(r)
    targets = {(h, i): outer(basis(h, i)) for h, i in product(range(2), D)}
    total = {key: [Q(0)] * 16 for key in blocks}
    count = 0
    for p in permutations((1, 2, 3)):
        perm = (0, *p)
        assert all(perm[i ^ j] == perm[i] ^ perm[j] for i, j in IJ)
        for shift, phase in IJ:
            count += 1
            for (h, i), z in blocks.items():
                label = 4
                if i != 4:
                    proj = rotate(targets[h, i], perm, shift, phase)
                    (label,) = [j for j in D if proj == list(targets[h, j])]
                for m, v in enumerate(rotate(z, perm, shift, phase)):
                    total[h, label][m] += v
    assert count == 96
    eye = [Q(i == j) for i, j in IJ]
    for h in range(2):
        effects = [[4 * t / count for t in total[h, k]] for k in range(5)]
        assert effects[4] == [(1 - rate) * t for t in eye]
        for i in D:
            assert effects[i] == [
                (rate - 4 * wrong / 3) * t + wrong * u / 3
                for t, u in zip(targets[h, i], eye, strict=True)
            ]
        # Every pair separately has the asserted loss and leakage.
        for i, j in PAIRS:
            mix = [
                (x + y) / 2 for x, y in zip(targets[h, i], targets[h, j], strict=True)
            ]
            out = [dot(e, mix) for e in effects]
            assert sum(out) == 1 and out[4] == 1 - rate
            assert sum(out[k] for k in D if k not in (i, j)) == 2 * wrong / 3
    print("tan(delta)", r, "rate", rate, "wrong", wrong, "leakage", 2 * wrong / 3)


def check():
    geometry()
    cost_extension()
    for r in (Q(0), Q(1, 50), Q(1, 24), Q(1, 22), Q(1, 18), Q(1, 17)):
        twirl(r)
    # A synthetic design point with all attempts retained.
    trials = 10**6
    width = Q(21, 2)
    radius = Q(1, 50)
    systematic = Q(1, 1000)
    assert 2 * trials * (radius / width) ** 2 > 7  # exp(7)>1000
    assert sum(Q(7**j, factorial(j)) for j in range(18)) > 1000
    # At k=7 the sharp score is (sqrt(417)-15)/8.
    ceiling = Q(678, 1000)
    assert (8 * ceiling + 15) ** 2 > 417
    score = Q(780000, trials) - width * Q(3900, trials)
    assert score == Q(73905, 100000) and score > ceiling + radius + width * systematic
    print(
        "Design only: observed score",
        score,
        "sufficient threshold",
        ceiling + radius + width * systematic,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
