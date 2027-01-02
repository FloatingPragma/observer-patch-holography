"""Exact rational checks for ASYMMETRIC.md. Run python3 -IBS asymmetric.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path


BASE = run_path(str(Path(__file__).with_name("flags.py")))
BITS, LISTS, LABELS = (BASE[name] for name in ("BITS", "LISTS", "LABELS"))
PAIR, COUPLE, OBSERVE = (BASE[name] for name in ("pair", "coupling", "observe"))
X, Z = BASE["X"], BASE["Z"]
B, E0, E1, G = LISTS


def axis(v):
    """Z and X coefficients. The minus eigenvector is proportional to (-v,1)."""
    return (1 - v * v) / (1 + v * v), 2 * v / (1 + v * v)


def law(values):
    assert sum(values) == 1 and min(values) >= 0
    return dict(zip(LISTS, values, strict=True))


def quantum(t, f, angles, command):
    """Contract each pair of projectors. Bob uses command j on the active flag."""
    table = {}
    for x, z, a, b, c in product(BITS, BITS, BITS, LABELS, BITS):
        j, i = b
        wing = axis(angles[z])
        if j is None:
            w = (1 - f) * (a == 0) * PAIR(t, wing, z, c, Z, i)
        else:
            w = f * PAIR(t, wing, z, c, axis(command), 1 - j)
            w *= PAIR(t, (Z, X)[x], 0, a, axis((-1) ** j * t), i)
        table[x, z, a, b, c] = w
    assert min(table.values()) >= 0
    return table


def alice_laws(p):
    """Resolve the two reported outcomes into lists at each command."""
    variance = p * (1 - p)
    weights = (1 - 2 * variance, 2 * variance)
    lists = {
        (0, 1): law((F(1, 2), 0, F(1, 2), 0)),
        (1, 1): law((0, F(1, 2), 0, F(1, 2))),
    }
    for j in BITS:
        neg = (p * p / weights[0], F(1, 2) - (-1) ** j * variance / weights[0])
        lists[j, 0] = COUPLE(neg, upper=j == 1)
    average = (
        law((variance, p * p, F(1, 2) - variance, F(1, 2) - p * p)),
        law((p * p, variance, F(1, 2) - p * p, F(1, 2) - variance)),
    )
    for j, u in product(BITS, LISTS):
        assert sum(weights[i] * lists[j, i][u] for i in BITS) == average[j][u]
    return weights, lists


def shared(p, f, errors, commands, joint, table):
    """Build a shared law by report and verify the resulting joint observations."""
    weights, lists = alice_laws(p)
    mass = Counter()
    for j, i in LABELS:
        if j is None:
            w = (1 - f) * (1 - p, p)[i]
            left = law((0, 0, 0, 1))
            negative = tuple(1 - e if i else e for e in errors)
        else:
            w = f * commands[j] * weights[i]
            left = lists[j, i]
            negative = tuple(joint[j, z] / commands[j] for z in BITS)
        assert w > 0 and min(negative) >= 0 and max(negative) <= 1
        for u in LISTS:
            right = COUPLE(negative, upper=j is not None and u != G)
            for v in LISTS:
                mass[u, v, (j, i)] = w * left[u] * right[v]
        for x, z, a, c in product(BITS, repeat=4):
            read = sum(
                mass[u, v, (j, i)] for u, v in BASE["PAIRS"] if u[x] == a and v[z] == c
            )
            alice = sum(left[u] for u in LISTS if u[x] == a)
            assert read == w * alice * (negative[z] if c else 1 - negative[z])
            assert read == table[x, z, a, (j, i), c]
    assert sum(mass.values()) == 1
    return mass


def scores(table):
    """Read the three contrasts and the marginals before independent erasure."""

    def j(x, z, command, a=1):
        return table[x, z, a, (command, 1), 1]

    l0 = j(0, 0, 0) - j(1, 0, 0, 0) - j(0, 1, 0)
    l1 = j(0, 1, 1) - j(1, 1, 1) - j(0, 0, 1)
    off = table[1, 0, 0, (None, 1), 1] - table[1, 1, 0, (None, 1), 0]
    return l0, l1, off


def controls():
    """Check each linear inequality on every pair of deterministic lists."""
    for u, v in BASE["PAIRS"]:
        assert (u[0] + u[1] - 1) * v[0] - u[0] * v[1] <= (u == B and v == E0)
        assert (u[0] - u[1]) * v[1] - u[0] * v[0] <= (u == E0 and v == E1)
        assert (1 - u[1]) * (v[0] + v[1] - 1) <= (not u[1] and v == B)


def experiment(t, f, k, unequal=False):
    p = t * t / (1 + t * t)
    angles = (k * t, t / k if unequal else k * t)
    errors = tuple(v * v / (1 + v * v) for v in angles)
    n = tuple(p + e * (1 - 2 * p) for e in errors)
    table = quantum(t, f, angles, k if unequal else F(1))
    if unequal:
        w0 = ((1 - p) * k * k + p) / (1 + k * k)
        commands = (w0, 1 - w0)
        joint = {(j, z): n[z] * (j == z) for j, z in product(BITS, repeat=2)}
    else:
        commands = (F(1, 2), F(1, 2))
        d = 2 * k / (1 + k * k)
        joint = {
            (j, z): n[z] * (1 + (-1) ** (j + z) * d) / 2
            for j, z in product(BITS, repeat=2)
        }
    mass = shared(p, f, errors, commands, joint, table)
    a = (f * p, f / 2)
    for x, z, u, v in product(BITS, repeat=4):
        expected = (a[x] if u else 1 - a[x]) * (n[z] if v else 1 - n[z])
        assert sum(table[x, z, u, b, v] for b in LABELS) == expected
    l0, l1, off = scores(table)
    for j, value in enumerate((l0, l1)):
        assert value == f * p * (1 - p) * (joint[j, j] - joint[j, 1 - j])
    assert off == (1 - f) * p * (1 - sum(errors))
    return table, mass, p, n, a, off


def priors(a, n, r, off, eta):
    both = r * a[0]
    left = law((both, a[0] - both, a[1] - both, 1 - sum(a) + both))
    common = eta * off / left[G]
    right = law((common, n[0] - common, n[1] - common, 1 - sum(n) + common))
    return left, right


def equal(t, f, k):
    table, mass, p, n, a, off = experiment(t, f, k)
    total = 4 * k * (1 - p) / (1 + k * k)
    cost = (1 - f) * (1 - k * k * t * t) / (1 + k * k)
    u = 1 - f * (1 + p) / 2
    assert n[0] == n[1] and cost == off / n[0]
    eta = 1 / (total + cost / u)
    assert F(1, 4) < eta < F(1, 2)
    left, right = priors(a, n, F(1, 2), off, eta)
    assert left[G] == u and right[E0] == right[E1] == eta * n[0] * total
    l0, l1, inactive = scores(table)
    assert eta * l0 == left[B] * right[E0]
    assert eta * l1 == left[E0] * right[E1]
    assert eta * inactive == left[G] * right[B]
    OBSERVE(table, mass, left, right, eta)
    return eta, a, n[0], l0 + l1, inactive


def unequal(k):
    """Use a rational split for finite examples in the unequal-angle limit."""
    t = f = k * k
    table, mass, p, n, a, off = experiment(t, f, k, unequal=True)
    # Verify the columns used in the limiting ratio table before erasure.
    e = tuple(v * v / (1 + v * v) for v in (k * t, t / k))
    w0 = ((1 - p) * k * k + p) / (1 + k * k)
    w = (w0, 1 - w0)
    variance = p * (1 - p)
    d = (
        law((variance, p * p, F(1, 2) - variance, F(1, 2) - p * p)),
        law((p * p, variance, F(1, 2) - p * p, F(1, 2) - variance)),
    )
    for u in LISTS:
        inactive = (1 - f) * (u == G)
        assert sum(mass[u, B, b] for b in LABELS) == off * (u == G)
        for j, only in enumerate((E0, E1)):
            expected = inactive * ((1 - p) * e[j] + p * e[1 - j]) + f * n[j] * d[j][u]
            assert sum(mass[u, only, b] for b in LABELS) == expected
        expected = inactive * (1 - p) * (1 - sum(e))
        expected += f * sum((w[j] - n[j]) * d[j][u] for j in BITS)
        assert sum(mass[u, G, b] for b in LABELS) == expected
    eta = F(381, 1000)
    r = F(618, 1000)
    OBSERVE(table, mass, *priors(a, n, r, off, eta), eta)
    high = F(383, 1000)
    assert min(n) > high * off
    assert sum(high * (1 - p) * v / (v - high * off) for v in n) > 1


def check():
    controls()
    for t, f, k in product((F(1, 3), F(1, 100)), (F(1, 3), F(1, 100)), (F(3, 4), F(1))):
        equal(t, f, k)
    eta, a, n, total, inactive = equal(F(1, 3), F(1, 3), F(3, 4))
    assert eta == F(6125, 13584)
    assert a == (F(1, 30), F(1, 6)) and n == F(5, 34)
    assert total / 2 == F(9, 2125) and inactive / 2 == F(1, 34)
    assert total / 2 - a[0] * (n - inactive / (2 * (1 - a[1]))) == F(13, 25500)
    tau = F(8, 10**5)
    low = (inactive / 2 - 2 * tau) / (1 - a[1] + tau)
    gap = total / 2 - 6 * tau - (a[0] + tau) * (n + tau - low)
    assert gap > F(11, 10**6)
    for k in (F(1, 50), F(1, 100)):
        unequal(k)
    print(
        "Exact threshold:", eta, "and gap above 0.000011 after 0.00008 perturbations."
    )
    print("Unequal angles at k = 1/50 and 1/100: 0.381 fits and 0.383 fails.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
