"""Exact checks for FLAGS.md. Run with python3 -IBS flags.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import product


BITS = (0, 1)
# A bit of one denotes a negative reading. Order the lists as in FLAGS.md.
BOTH, ONLY_0, ONLY_1, NEITHER = LISTS = ((1, 1), (1, 0), (0, 1), (0, 0))
PAIRS = tuple(product(LISTS, repeat=2))
LABELS = ((None, 0), (None, 1), *product(BITS, repeat=2))
FAIL = None
X = (F(0), F(1))
Z = (F(1), F(0))


def projector(axis, bit):
    """Spectral projection for outcome (-1)^bit on axis c Z + s X."""
    c, s = axis
    assert c * c + s * s == 1
    sign = (-1) ** bit
    return (((1 + sign * c) / 2, sign * s / 2), (sign * s / 2, (1 - sign * c) / 2))


def pair(t, axis, setting, outcome, relay, result):
    """Contract both projectors with (|00> + t |11>)/sqrt(1+t^2)."""
    c, s = axis
    wing = projector((c, (-1) ** setting * s), outcome)
    bob = projector(relay, result)
    return sum(
        t ** (i + j) * wing[i][j] * bob[i][j] for i, j in product(BITS, repeat=2)
    ) / (1 + t * t)


def quantum(t, k):
    """Compute every joint reading before erasure directly from the measurements."""
    def axis(u):
        return (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)

    active = t * t
    alice, charlie = axis(k * t), axis(t)
    table = {}
    for x, z, a, b, c in product(BITS, BITS, BITS, LABELS, BITS):
        j, i = b
        if j is None:
            w = (1 - active) * (a == 0) * pair(t, charlie, z, c, Z, i)
        else:
            # Bob calls the minus outcome of X on Charlie's half command zero.
            w = active * pair(t, charlie, z, c, X, 1 - j)
            w *= pair(t, alice, x, a, (Z, X)[j], i)
        table[x, z, a, b, c] = w
    return table


def coupling(negative, upper):
    """A joint law of the two answers at an endpoint of the allowable interval."""
    a, b = negative
    both = min(a, b) if upper else max(F(0), a + b - 1)
    law = dict(zip(LISTS, (both, a - both, b - both, 1 - a - b + both), strict=True))
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    for j in BITS:
        assert sum(w for s, w in law.items() if s[j]) == negative[j]
    return law


def midpoint(m):
    low, high = (coupling((m, m), upper) for upper in (False, True))
    return {s: (low[s] + high[s]) / 2 for s in LISTS}


def shared(labels, table):
    """Check the stated conditional laws and form a shared classical realization."""
    mass = Counter()
    assert sum(w for w, _, _ in labels.values()) == 1
    for b, (w, left, right) in labels.items():
        assert w > 0
        for x, z, a, c in product(BITS, repeat=4):
            expected = w * (left[x] if a else 1 - left[x])
            expected *= right[z] if c else 1 - right[z]
            assert table[x, z, a, b, c] == expected
        alice = coupling(left, upper=b[0] == 1)
        charlie = coupling(right, upper=False)
        for u, v in PAIRS:
            mass[u, v, b] = w * alice[u] * charlie[v]
    assert sum(mass.values()) == 1
    return mass


def observe(table, mass, left, right, rate):
    """Select the reports from independent lists, then check all entries and failures."""
    assert sum(left.values()) == sum(right.values()) == 1
    assert min(left.values()) >= 0 and min(right.values()) >= 0
    recorded = Counter()
    for u, v in PAIRS:
        prior = left[u] * right[v]
        used = sum(mass[u, v, b] for b in LABELS)
        assert rate * used <= prior
        if not prior:
            continue
        law = {b: rate * mass[u, v, b] / prior for b in LABELS}
        law[FAIL] = 1 - sum(law.values())
        assert min(law.values()) >= 0
        for x, z, b in product(BITS, BITS, law):
            recorded[x, z, u[x], b, v[z]] += prior * law[b]
    for x, z, a, c in product(BITS, repeat=4):
        for b in LABELS:
            assert recorded[x, z, a, b, c] == rate * table[x, z, a, b, c]
        marginal = sum(table[x, z, a, b, c] for b in LABELS)
        assert recorded[x, z, a, FAIL, c] == (1 - rate) * marginal


def half_rate_gap(table, target_a, target_n, total, k2):
    """Bound perturbations of eleven event probabilities at half success."""
    # Check the three linear bounds on every pair of deterministic lists
    # for the corresponding report. All other reports score zero.
    for u, v in PAIRS:
        assert (u[0] + u[1] - 1) * v[0] - v[1] <= (u == BOTH and v == ONLY_0)
        assert (u[0] - u[1]) * v[1] - v[0] <= (u == ONLY_0 and v == ONLY_1)
        assert v[0] + v[1] - 1 <= (v == BOTH)

    # Successful reports carry half their original weight. The other half
    # contributes to the outer marginals through the single failure label.
    off, zero, one = (None, 1), (0, 1), (1, 1)

    def report(b, z, c):
        return sum(table[0, z, a, b, c] for a in BITS) / 2

    a = sum(table[0, 0, 1, b, c] for b, c in product(LABELS, BITS))
    n = [sum(table[0, z, u, b, 1] for u, b in product(BITS, LABELS)) for z in BITS]
    assert a == target_a and n == [target_n, target_n]
    l0 = (table[0, 0, 1, zero, 1] - table[1, 0, 0, zero, 1]) / 2 - report(zero, 1, 1)
    l1 = (table[0, 1, 1, one, 1] - table[1, 1, 1, one, 1]) / 2 - report(one, 0, 1)
    inactive = report(off, 0, 1) - report(off, 1, 0)
    assert min(l0, l1, inactive) > 0
    assert l0 + l1 == a * target_n * total / 2 and inactive == target_n * k2 / 2
    gap = l0 + l1 - a * (max(n) - inactive)
    assert gap == F(187289, 1323936785000) > F(141, 10**9)
    tau = F(2, 10**8)
    cost = 6 * tau + (a + tau) * (max(n) - inactive + 3 * tau) - a * (max(n) - inactive)
    assert cost == tau * (6 + 3 * a + target_n * (1 - k2 / 2) + 3 * tau)
    assert cost < F(121, 10**9) < gap


def check(t, k):
    assert 0 < t <= F(1, 10) and F(1, 2) <= k <= F(2, 3)
    f = t**2
    p = f / (1 + f)
    c, s = (1 - k * k * f) / (1 + k * k * f), 2 * k * t / (1 + k * k * f)
    d = 1 - 2 * p
    e = (1 - c) / 2
    m, n = e + p * c, 2 * p * (1 - p)
    delta = s * t / (1 + f)
    weights = (1 - p, p)
    labels = {}
    for i in BITS:
        labels[None, i] = (1 - f) * weights[i], (0, 0), ((p, 1 - p)[i],) * 2
        labels[0, i] = f * weights[i] / 2, ((e, 1 - e)[i],) * 2, (2 * n, 0)
        labels[1, i] = f / 4, tuple(m - (-1) ** (x + i) * delta for x in BITS), (0, 2 * n)

    table = quantum(t, k)
    mass = shared(labels, table)
    for x, z, a, u in product(BITS, repeat=4):
        expected = (f * m if a else 1 - f * m) * (n if u else 1 - n)
        assert sum(table[x, z, a, b, u] for b in LABELS) == expected
    for j, i, x in product(BITS, repeat=3):
        assert not sum(table[x, 1 - j, a, (j, i), 1] for a in BITS)

    # Compute the three necessary masses directly from the joint readings.
    both = table[0, 0, 1, (0, 1), 1] - table[1, 0, 0, (0, 1), 1]
    only = table[0, 1, 1, (1, 1), 1] - table[1, 1, 1, (1, 1), 1]
    off = table[0, 0, 0, (None, 1), 1] - table[0, 1, 0, (None, 1), 0]
    assert (both, only, off) == (f * n * p * c, f * n * delta, (1 - f) * p * d)
    k0, k1, k2 = both / (f * m * n), only / (f * m * n), off / n
    total = k0 + k1
    assert total == (1 - k * k * f + 2 * k) / (1 + k * k)
    assert k2 == (1 - f) ** 2 / 2
    assert k1 > k2 * f * m / (1 - 2 * f * m) ** 2
    split = k0 / total
    u = 1 - f * m * (2 - split)
    rate = 1 / (total + k2 / u)
    assert F(1, 4) < rate < F(1, 2)

    a = f * m * split
    y = rate * n * total
    left = dict(zip(LISTS, (a, f * m - a, f * m - a, u), strict=True))
    right = dict(zip(LISTS, (n - y, y, y, 1 - n - y), strict=True))
    assert (a * y, (f * m - a) * y, u * (n - y)) == (
        rate * both, rate * only, rate * off
    )
    observe(table, mass, left, right, rate)
    observe(table, mass, midpoint(f * m), midpoint(n), F(1, 4))
    if (t, k) == (F(1, 10), F(5, 8)):
        half_rate_gap(table, f * m, n, total, k2)
    return rate


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    example = check(F(1, 10), F(5, 8))
    assert example == F(354150907520, 745602113393)
    for t, k in product((F(1, 10), F(1, 1000)), (F(1, 2), F(2, 3))):
        check(t, k)
    print("Exact success threshold at t = 1/10, k = 5/8:", example)
    print("All six labels, failures, three necessary bounds and two classical models checked.")
    print("Half-success exclusion survives absolute event probability errors of 2e-8.")
