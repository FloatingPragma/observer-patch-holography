"""Adaptive squared-contrast prediction with two measured anchor rows."""

from fractions import Fraction as F
from itertools import product


def clip(x, t):
    return min(t, max(-t, x))


def recover(n, scan, delta):
    """Return factors of an estimated Gram matrix. scan(i,j) reads the midpoint."""
    assert n >= 2 and delta >= 0
    q = [min(F(1), max(F(0), F(scan(i, i)))) for i in range(n)]
    delta = F(delta)
    seen = {}

    def cross(i, j):
        if i == j:
            return q[i]
        key = tuple(sorted((i, j)))
        if key not in seen:
            seen[key] = 2 * F(scan(*key)) - (q[i] + q[j]) / 2
        return seen[key]

    a = max(range(n), key=q.__getitem__)
    if q[a] <= delta:
        return []
    t = q[a] + delta
    u = [clip(cross(i, a), t) for i in range(n)]
    first = [(u, t)]
    r = [q[i] - u[i] ** 2 / t for i in range(n)]
    b = max(range(n), key=r.__getitem__)
    if r[b] <= 9 * delta:
        return first
    h = r[b] + 9 * delta
    v = [clip(cross(i, b) - u[i] * u[b] / t, h) for i in range(n)]
    return first + [(v, h)]


def predict(factors, c):
    return sum(
        sum(x * y for x, y in zip(row, c, strict=True)) ** 2 / t for row, t in factors
    )


def endpoints():
    # M=diag(1,(1+i sqrt(8))/3), basis inputs then four balanced inputs.
    # Both basis readings are one. Their midpoint must stay rational.
    populations = (F(1), F(0), *[F(1, 2)] * 4)

    def scan(i, j):
        a = (populations[i] + populations[j]) / 2
        b = (1 - a) / 3
        return (a + b) ** 2 + 8 * b * b

    n = len(populations)
    out = recover(n, scan, 0)
    assert scan(0, 1) == F(2, 3)
    for i, j in product(range(n), repeat=2):
        weights = [F((k == i) + (k == j), 2) for k in range(n)]
        value = predict(out, weights)
        assert isinstance(value, F) and value == scan(i, j)

    for count in range(5):
        pairs = {
            (min(i, j), max(i, j)) for i in range(count) for j in range(n) if i != j
        }
        assert n + len(pairs) == n + count * n - count * (count + 1) // 2 <= 5 * n - 10


def check():
    endpoints()
    for data in (
        [(0, 0)] * 8,
        [(j, 0) for j in range(-4, 4)],
        [(0, 5), (2, 0), (3, 4), (2, -3), (0, 0), (1, -1), (-1, 4), (-5, 2)],
        [(4, 0), (7, 0), (8, 1), (2, 0), (4, 0), (-4, 0), (-2, 0), (-6, 0)],
    ):
        gram = [[(a * c + b * d) * F(1, 100) for c, d in data] for a, b in data]
        for delta in [F(0), F(1, 10**6), F(1, 500), F(1, 100), F(1, 10)]:
            for seed in range(8):
                calls = set()

                def scan(i, j):
                    assert (i, j) not in calls
                    calls.add((i, j))
                    err = delta * ((i * 11 + j * 23 + seed) % 7 - 3) / 3
                    return (gram[i][i] + 2 * gram[i][j] + gram[j][j]) / 4 + err

                n = len(data)
                out = recover(n, scan, delta)
                assert len(calls) <= 3 * n - 3
                for i, j in product(range(n), repeat=2):
                    g = sum(v[i] * v[j] / t for v, t in out)
                    assert abs(g - gram[i][j]) <= 48 * delta
    # The two opposite balanced preparations reveal each squared
    # off-diagonal sum without a phase reference or any anchor.
    for a, b, c, d in product(range(-2, 3), repeat=4):
        # M_01=(a+ib)/8 and M_10=(c+id)/8, midpoint amplitude 1/4.
        def difference(x, y):
            return sum(F((4 + sign * x) ** 2 + y * y, 512) for sign in (-1, 1)) - F(
                1, 16
            )

        assert 2 * (difference(a + c, b + d) + difference(d - b, a - c)) == F(
            a * a + b * b + c * c + d * d, 64
        )
    # A coherent three-level input and a mixed one with exactly the same populations.
    # A=(I+i X_01)/2. Atoms are the three eigeninputs and the six real +/- pairs.
    values = [(F(1, 2), F(k, 2)) for k in (0, 0, 0, 1, -1, 0, 0, 0, 0)]

    def read(i, j):
        return sum(
            ((x + y) / 2) ** 2 for x, y in zip(values[i], values[j], strict=True)
        )

    out = recover(len(values), read, 0)
    assert predict(out, [F(1, 3)] * 3 + [0] * 6) == F(1, 4)
    assert predict(out, [F(1, 3)] * 3 + [F(1, 3), -F(1, 3)] * 3) == F(1, 4) + F(1, 9)
    print(
        "Zero, collinear and two-component amplitudes, signed inputs and midpoint errors pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
