"""Exact two-label quantum and classical checks for TWO_LIMIT.md.

Run python3 -IBS two_limit.py. All probabilities use rationals or one real
quadratic extension of the rationals using the arithmetic in third.py.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

ROOTS = run_path(str(Path(__file__).with_name("third.py")))["roots"]
BITS = (0, 1)
LISTS = tuple(product(BITS, repeat=2))
PAIRS = tuple(product(LISTS, repeat=2))
STAR, OTHER, FAIL = 0, 1, 2


def projector(vector):
    norm = sum(v * v for v in vector)
    return tuple(tuple(F(x * y, norm) for y in vector) for x in vector)


def complement(matrix):
    return tuple(
        tuple((i == j) - v for j, v in enumerate(row)) for i, row in enumerate(matrix)
    )


def quantum(t):
    """Born probabilities by direct contraction on the four qubits."""
    z = projector((0, 1))
    left = (z, projector((1, 1)))
    right = (z, projector((t**3, 1)))
    first = projector((0, 0, 0, 1))
    second = projector((0, 1, t, 0))
    four = range(4)
    yes = tuple(tuple(first[i][j] + second[i][j] for j in four) for i in four)
    relay = (yes, complement(yes))
    for report in relay:
        assert sum(report[i][i] for i in four) == 2
        for i, j in product(four, repeat=2):
            assert sum(report[i][k] * report[k][j] for k in four) == report[i][j]
    table = {}
    for x, y, a, b, c in product(BITS, repeat=5):
        alice = left[x] if a else complement(left[x])
        charlie = right[y] if c else complement(right[y])
        table[x, y, a, b, c] = (
            sum(
                t ** (2 * (i + j + k + last))
                * alice[i][k]
                * charlie[j][last]
                * relay[b][2 * i + j][2 * k + last]
                for i, j, k, last in product(BITS, repeat=4)
            )
            / (1 + t**4) ** 2
        )
    assert min(table.values()) >= 0
    return table


def lists(u, table):
    """Resolve the joint masses of the primed bits in each unprimed cell."""
    a, b, w, scale = u**4, u**2 / (1 + u), 1 + u**3, (1 + u**2) ** 2
    h, joint_prime = a * (1 + b) / w, (a + b) / 2
    d = a * u * (1 + 2 / (1 + u) + u**2) / (2 * w)
    blocks = {
        (STAR, 1, 1): (a, d, d, d),
        (STAR, 1, 0): (b * u, b * u / 2, h - d, h - d),
        (STAR, 0, 1): (b, joint_prime - d, b / w, joint_prime - d),
        (OTHER, 0, 0): (
            F(1),
            F(1, 2),
            (u**3 + b * u) / w,
            (u**3 + b * u * (1 - u) ** 2) / (2 * w),
        ),
        (OTHER, 1, 0): (b, b / 2, b * u**3 / w, 0),
        (OTHER, 0, 1): (b * u, b * u / 2, 0, 0),
    }
    mass = Counter()
    for (label, x, y), (total, left, right, joint) in blocks.items():
        values = total - left - right + joint, right - joint, left - joint, joint
        for (xp, yp), v in zip(LISTS, values, strict=True):
            mass[(x, xp), (y, yp), label] = v / scale
    assert min(mass.values()) >= 0 and sum(mass.values()) == 1
    for (x, y, i, report, j), expected in table.items():
        found = sum(mass[r, s, report] for r, s in PAIRS if r[x] == i and s[y] == j)
        assert found == expected
    return mass


def contrasts(table, u):
    """Compute the necessary masses from the measured entries alone."""
    p, ratio = u**2 / (1 + u**2), (1 + u) / (1 + u**3)
    for x, y, a, c in product(BITS, repeat=4):
        x1, y1 = (p, F(1, 2))[x], (p, p * ratio)[y]
        assert sum(table[x, y, a, b, c] for b in BITS) == (
            (x1 if a else 1 - x1) * (y1 if c else 1 - y1)
        )
    z, h, joint_prime, k = (table[x, y, 1, STAR, 1] for x, y in LISTS)
    leakage = table[0, 0, 0, STAR, 0]
    deficit = h + joint_prime - k + leakage
    assert z == p**2 and leakage == 0
    assert deficit == z * u * (1 + 2 / (1 + u) + u**2) / (2 * (1 + u**3))
    m0, m1, m2 = (z - deficit) / z, (h - deficit) / z, 2 * (joint_prime - deficit) / p
    assert F(5, 6) <= m0 <= m1 <= 1 and F(8, 9) < m2 < 1 - p
    if u == F(1, 9):
        assert (m0, m1, m2, ratio) == (
            F(6161, 7300),
            F(1558, 1825),
            F(67149, 74825),
            F(81, 73),
        )
        first = (z + h - 2 * deficit) / 2
        second = (joint_prime - deficit) / 2
        tau = F(3, 10**6)
        assert first == F(12393, 98170400) and second == F(67149, 24542600)
        gap = (first - 8 * tau) / (p + tau) + (second - 3 * tau) / (F(1, 2) + tau)
        assert gap - p * ratio - tau > F(3, 10000)
    return p, ratio, m0, m1, m2


def boundary(p, q, z, h, ell):
    """Find the crossing by clearing both positive denominators."""
    # h(1-r)(1-2pr) - q z r(1-2pr) - (q-1) ell r(1-r) = 0.
    a = 2 * p * (h + q * z) + (q - 1) * ell
    b = -h * (1 + 2 * p) - q * z - (q - 1) * ell
    (r,) = (r for r in ROOTS((a, b, h)) if -r < -F(2, 5) and r < F(3, 5))
    g = ell / (1 - 2 * p * r)
    rate = 1 / (z / (1 - r) + g)
    assert rate == q / (h / r + g)
    s = rate * g
    assert -rate < -F(1, 3) and rate < F(9, 20)
    assert -s < -F(8, 27) and s < F(1, 2)
    assert rate * z == (1 - r) * (1 - s)
    assert rate * h == r * (q - s)
    assert rate * ell == (1 - 2 * p * r) * s
    return rate, r, s


def observe(table, mass, p, q, r, s, rate):
    """Build both priors and Bob's choices. Check all 48 output probabilities."""
    left = (F(1, 2) - p + p * r, F(1, 2) - p * r, p * (1 - r), p * r)
    right = (1 - p - p * q + p * s, p * (q - s), p * (1 - s), p * s)
    one = r.scalar(1)
    assert sum(left) == sum(right) == one
    result = Counter()
    for i, a in zip(LISTS, left, strict=True):
        for j, c in zip(LISTS, right, strict=True):
            prior = a * c
            assert -prior < 0
            law = [rate * mass[i, j, label] * (1 / prior) for label in BITS]
            law.append(1 - sum(law))
            assert not min(law) < 0
            for x, y in LISTS:
                for label, value in enumerate(law):
                    result[x, y, i[x], label, j[y]] += prior * value
    for x, y, a, c in product(BITS, repeat=4):
        for b in BITS:
            assert result[x, y, a, b, c] == rate * table[x, y, a, b, c]
        total = sum(table[x, y, a, b, c] for b in BITS)
        assert result[x, y, a, FAIL, c] == (1 - rate) * total


def check():
    for (x, xp), (y, yp) in PAIRS:
        score = x * yp + xp * y - xp * yp + (1 - x) * (1 - y)
        assert score in BITS
        assert x * y - score <= (x * y == 1 and xp == yp == 0)
        assert x * yp - score <= (x * xp * yp == 1 and y == 0)
        assert xp * y - score <= (xp * y * yp == 1 and x == 0)
    for k in (3, 4, 5, 8, 16, 64, 256):
        t = F(1, k)
        table = quantum(t)
        mass = lists(t * t, table)
        data = contrasts(table, t * t)
        rate, r, s = boundary(*data)
        for eta in (rate, r.scalar(F(1, 3))):
            observe(table, mass, *data[:2], r, s, eta)
        lo, hi = 0, 1000000
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if rate < F(mid, 1000000):
                hi = mid
            else:
                lo = mid
        rounded = {3: 403306, 4: 372115, 8: 342916, 64: 333483}
        if k in rounded:
            assert -rate < -F(2 * rounded[k] - 1, 2000000)
            assert rate < F(2 * rounded[k] + 1, 2000000)
        print(f"t = 1/{k}: {lo}/10^6 <= threshold < {hi}/10^6")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
