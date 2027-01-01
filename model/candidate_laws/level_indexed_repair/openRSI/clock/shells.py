"""Three clocks and a coherent source. Run with python3 -IBS shells.py."""

from cmath import exp
from fractions import Fraction as F
from math import cos, pi, sqrt
from itertools import product

MASS, ADM, A, D = 1, 2, 5, 32
X = tuple(F(j, 10) for j in (7, 8, 9))
RADII = tuple(2 * ADM / (1 - x * x) for x in X)
H = 10000
T = 120
EXTRA = ((H // 2, 0, H // 2), (0, H, 0))


def lapse(m, r):
    return sqrt(1 - 2 * m / r)


def junction(r, v, acc):
    """Return the exterior and intermediate time rates and stress ratio."""
    a, b = (sqrt(1 - 2 * m / r + v * v) for m in (MASS, ADM))
    sigma = 2 * (a - b) / r  # units of 8 pi G
    p = (acc + ADM / r**2) / b - (acc + MASS / r**2) / a + (b - a) / r
    assert sigma > 0 and abs(p) < 0.36 * sigma
    assert abs(p / sigma - ((1 + v * v + 2 * r * acc) / (a * b) - 1) / 4) < 3e-13
    return b / (1 - 2 * ADM / r), a / (1 - 2 * MASS / r)


def traverse(first, last, panels=120):
    """Simpson checks only. Every traversal cancels in the contrast proof."""
    dt, du = 0.0, 0.0
    dr = last - first
    assert panels % 2 == 0
    for i in range(panels + 1):
        y = i / panels
        r = first + dr * y**3 * (10 - 15 * y + 6 * y * y)
        v = dr * 30 * y * y * (1 - y) ** 2 / T
        acc = dr * 60 * y * (1 - y) * (1 - 2 * y) / T**2
        outside, inside = junction(r, v, acc)
        factor = 1 if i in (0, panels) else 2 + 2 * (i % 2)
        dt += factor * outside
        du += factor * inside
    return T * dt / (3 * panels), T * du / (3 * panels)


def history(side, panels=120):
    dt, du, proper = 0.0, 0.0, 0.0
    for i, j in ((0, 1), (1, 2), (2, 1), (1, 0)):
        if i < j or i == 2:
            wait = X[i] * EXTRA[side][i]
            rates = junction(float(RADII[i]), 0, 0)
            dt += wait * rates[0]
            du += wait * rates[1]
            proper += wait
        exterior, middle = traverse(float(RADII[i]), float(RADII[j]), panels)
        dt += exterior
        du += middle
        proper += T
    return lapse(ADM, D) * dt, proper, lapse(MASS, A) * du


def joint(phi, delta, gamma):
    """Correlations of source and clock, in the branch-zero clock frame."""
    pauli = (
        ((0, 1), (1, 0)),
        ((0, -1j), (1j, 0)),
        ((1, 0), (0, -1)),
    )
    pairs = list(product(range(2), repeat=2))
    amp = {(s, c): exp(1j * s * (phi - c * delta)) / 2 for s, c in pairs}

    def corr(i, j):
        return sum(
            amp[s, c]
            * amp[u, v].conjugate()
            * pauli[i][u][s]
            * pauli[j][v][c]
            * (1 if s == u else gamma)
            for (s, c), (u, v) in product(pairs, repeat=2)
        ).real

    return corr(2, 0), abs(complex(corr(0, 2), corr(1, 2)))


def main():
    assert sum(EXTRA[0]) == sum(EXTRA[1])
    assert [sum(x * w for x, w in zip(X, row)) for row in EXTRA] == [8000] * 2
    assert RADII[0] > A and RADII[2] < 22 < D
    assert max(b - a for a, b in zip(RADII, RADII[1:])) < 10
    lower = X[0] ** 2
    assert (1 - lower + 2 * 22 * 6 * F(10, T * T)) / (4 * lower) < F(36, 100)
    rates = [float(x) / lapse(MASS, r) for x, r in zip(X, RADII)]
    diff = H * lapse(MASS, A) * (rates[1] - (rates[0] + rates[2]) / 2)
    assert 38.13802 < diff < 38.13803
    omega = pi / diff
    for n in (120, 240):
        left, right = (history(k, n) for k in (0, 1))
        assert abs(left[0] - right[0]) < 1e-10 and left[1] == right[1] == 8480
        assert abs(right[2] - left[2] - diff) < 1e-10
    for phi, error, gamma in product(
        (0.0, 1.7, -0.33), (0.0, 0.15, -0.23), (0.0, 0.7, 1.0)
    ):
        z, contrast = joint(phi, pi + error, gamma)
        assert abs(z - cos(error / 2) ** 2) < 1e-13
        assert abs(contrast - gamma * abs(cos(error / 2))) < 1e-13
    for phi in (0.0, 2.1):
        assert sum(joint(phi, 0, 1)) < 1e-13  # equal schedules
    print(
        f"D and shell agree between arms. Inner difference {diff:.9f}, gap {omega:.10f}"
    )
    print("Three Pauli correlations give 2 coherent, 1 dephased and 0 equal schedules.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
