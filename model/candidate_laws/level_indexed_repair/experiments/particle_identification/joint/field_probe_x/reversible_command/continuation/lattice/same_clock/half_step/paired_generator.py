"""Can the measured Euclidean generator also account for the paired real-time reports?"""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial
from pathlib import Path
from runpy import run_path


def determinant(matrix):
    total = 0
    for order in permutations(range(4)):
        term = (-1) ** sum(x > y for j, x in enumerate(order) for y in order[j + 1 :])
        for i, j in enumerate(order):
            term *= matrix[i][j]
        total += term
    return total


def certificate(rates, times):
    # |log((1+x)/(1-x))-partial| <= 2 x^81 / (81(1-x^2)).
    def partial(x):
        bound = 2 * x**81 / (81 * (1 - x * x))
        assert 0 < bound < F(1, 10**25)
        return sum(2 * x**i / i for i in range(1, 81, 2))

    numerator = partial(F(9, 23))
    denominator = 2 * partial(F(1, 3))
    scale = 10**22
    ratio = F((scale * numerator) // denominator, scale)
    assert F(1, 2) < ratio < 1
    assert ratio - F(2, scale) < numerator / (denominator + F(2, 10**25))
    assert (numerator + F(1, 10**25)) / denominator < ratio + F(2, scale)

    def cosine(x):
        # Argument error < 56e-22. Taylor to degree 159. Truncate on output.
        assert abs(x) <= 28 and F(28**160, factorial(160)) < F(1, scale)
        term = 1
        value = F(1)
        for i in range(2, 160, 2):
            term *= -F(x * x) / ((i - 1) * i)
            value += term
        return F((scale * value) // 1, scale)

    def column(t):
        a = ratio * t
        c, ca, cb, d, e = map(cosine, (t, a, 2 * t, a - t, a - 2 * t))
        return (
            1,
            (3 + 2 * ca + 4 * c) / 9,
            (3 + 2 * cb + 4 * d) / 9,
            (1 + 4 * c + 2 * d + 2 * e) / 9,
        )

    columns = [column(x) for x in times]
    # Each entry error < 1e-19 and magnitude < 2.
    # Telescoping four factors in each of 24 determinant terms.
    error = 24 * 4 * 2**3 * F(1, 10**19)
    target = (1, *rates)
    den = determinant(columns)
    assert abs(den) > error
    weights = []
    for index in range(4):
        m = columns.copy()
        m[index] = target
        num = determinant(m)
        if den < 0:
            num = -num
        assert num > error
        lo, hi = (num - error) / (abs(den) + error), (num + error) / (abs(den) - error)
        weights.append(int(lo * 10**8))
        assert int(hi * 10**8) == weights[-1]
    # For the control without an intermediate projection, add durations.
    # Weights are truncated down, losing < 4e-8 of total probability.
    # The pair measure loses < 8e-8, cosine errors add < 1e-19.
    continuous = F()
    for (s, p), (t, q) in product(zip(times, weights), repeat=2):
        total = s + t
        a = (3 + 2 * cosine(ratio * total) + 4 * cosine(total)) / 9
        continuous += F(p * q, 10**16) * (1 + 2 * a) / 3
    bound = F(1, 10**7)
    digits = int((continuous - bound) * 10**5)
    assert int((continuous + bound) * 10**5) == digits
    return times, weights, digits


def one_turn():
    def log_bound(x):
        error = 2 * x**21 / (21 * (1 - x * x))
        lo = sum(2 * x**i / i for i in range(1, 21, 2))
        return lo, lo + error

    n, m = log_bound(F(9, 23))
    d, e = log_bound(F(1, 3))
    ratio = F(596323, 10**6)
    assert ratio - F(1, 10**6) < n / (2 * e) < m / (2 * d) < ratio + F(1, 10**6)

    def cos(x):
        assert abs(x) < 13 and F(13**60, factorial(60)) < F(1, 10**6)
        return sum((-1) ** i * x ** (2 * i) / factorial(2 * i) for i in range(30))

    step = F(44, 7 * 64)
    for i in range(65):
        t = step * i
        a = t * ratio
        # Every cosine has error at most 8e-6 including its argument.
        u, v, w, z, h = map(cos, (a, t, 2 * t, a - t, a - 2 * t))
        A = (3 + 2 * u + 4 * v) / 9
        B = (3 + 2 * w + 4 * z) / 9
        C = (1 + 4 * v + 2 * z + 2 * h) / 9
        assert -A + 2 * B + C + F(1, 16) - 4 * F(8, 10**6) > F(3, 100)
    # |g''| < 4. Bound between samples by linear interpolation.
    assert F(3, 100) - 4 * step**2 / 8 > F(1, 40)
    assert F(1, 40) / (F(1, 40) + F(39, 16)) == F(2, 197)


def unobserved():
    # Offsets of the B cosine Gram matrix, without intermediate registration.
    f = F(1, 16)
    k1, k2 = [(3 * f**n - 1) / 2 for n in [1, 2]]
    assert (k1, k2) == (F(-13, 32), F(-253, 512))
    # Test the four-date matrix on (1,1,1,1) and (1,x,x,1).
    assert (4 * (-2 - 3 * k1) + 15) / 27 == F(95, 216)
    x = -(k1 + k2) / (1 + k1)
    k3 = -1 - 2 * x * (k1 + k2) - x * x * (1 + k1)
    assert (4 * k3 + 5) / 9 == F(27937, 38912)
    assert [(1 + 2 * f**n) / 3 for n in [2, 3]] == [F(43, 128), F(683, 2048)]


def exclusion():
    # Try to fit all three mode correlations to within 1/90 of their measured values.
    tolerance = F(1, 20)
    n = 256
    dv = F(1, 2 * n)
    du = tolerance + 2 * dv
    dz = tolerance / 2 + 2 * dv
    for j in range(-n, n):
        v = F(2 * j + 1, 2 * n)
        u = F(15, 32) - 2 * v
        z = -F(7, 64) - v * v
        if abs(u) > 1 + du or abs(z) > 1 + dz:
            continue
        if (
            abs(2 * v + (1 + 2 * v) * z - u - F(5, 8))
            > tolerance + 4 * dv + 3 * dz + du
        ):
            continue
        err = (2 + max(du, dv, dz) + 2 * (1 + du) * (1 + dz)) * (du + dv + dz)
        assert abs(u * u + v * v + z * z - 2 * u * v * z - 1) > err


def read(reader, series):
    # Fit only the first lag of three centred contrasts. Hold out the second
    # lag, the fourth question and every individual triple cell.
    size = 20736
    axes = reader["AXES"]

    def corr(k, axis):
        score = [3 * int(reader["question"](axis, s) == 0) - 1 for s in series]
        return F(sum(score[i] * score[i + k] for i in range(size)), 2 * size)

    rates = tuple(corr(1, q) for q in axes[:3])
    assert rates == (F(7, 16), F(1, 16), F(1, 4))
    laws = [
        certificate(rates, grid)
        for grid in ((1, 5, 7, 8), (5, 8, 13, 14), (5, 6, 7, 13))
    ]
    exclusion()
    one_turn()
    unobserved()
    predicted = (*rates, rates[2])
    for q, r in zip(axes, predicted, strict=True):
        assert corr(1, q) == r and corr(2, q) == r * r

    def probability(x, y):
        return (
            1
            + sum(
                r * (3 * int(reader["question"](q, x) == reader["question"](q, y)) - 1)
                for q, r in zip(axes, predicted, strict=True)
            )
        ) / 9

    counts = Counter(zip(series[:-2], series[1:-1], series[2:], strict=True))
    for x, y, z in product(reader["GRID"], repeat=3):
        assert counts[x, y, z] == (size // 9) * probability(x, y) * probability(y, z)
    same = sum(series[i][0] == series[i + 2][0] for i in range(size))
    assert F(same, size) == F(59, 128)
    assert [p for _, p, _ in laws] == [
        [17239371, 46027480, 34086669, 2646478],
        [13141271, 52861783, 33782629, 214314],
        [40420015, 34040657, 21294437, 4244888],
    ]
    assert [d for _, _, d in laws] == [65384, 48639, 73643]
    return rates, same, laws


def check(folder):
    reader = run_path(str(folder / "read.py"))
    data = reader["load"]()
    code = reader["R"]["table"]()
    for name in ("5/1", "6/-1"):
        series, _ = reader["observe"](data[name], code)
        print(name, read(reader, series), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check(Path(__file__).resolve().parent)
