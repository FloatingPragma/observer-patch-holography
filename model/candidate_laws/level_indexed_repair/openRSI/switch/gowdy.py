"""Numerical checks of GOWDY.md. Python 3.10+, standard library."""

from cmath import exp as phase
from math import exp, fsum, isclose, log, pi, sqrt

GAMMA = 0.577215664901532860606512090082


def hankel(x):
    """Power series for H0^(2) and H1^(2) via -H0', on the tested interval."""
    assert 0.001 <= x <= 10
    j, jp, h, hp = [], [], [], []
    term, harmonic = 1.0, 0.0
    for m in range(60):
        deriv = (2 * m / x) * term
        j.append(term)
        jp.append(deriv)
        h.append(-harmonic * term)
        hp.append(-harmonic * deriv)
        term *= -((x / (2 * (m + 1))) ** 2)
        harmonic += 1 / (m + 1)
    assert abs(term) < 1e-70
    j0, j1 = fsum(j), -fsum(jp)
    prefactor = log(x / 2) + GAMMA
    y0 = (2 / pi) * (prefactor * j0 + fsum(h))
    y1 = (2 / pi) * (prefactor * j1 - j0 / x - fsum(hp))
    close(j1 * y0 - j0 * y1, 2 / (pi * x))
    return complex(j0, -y0), complex(j1, -y1)


def close(a, b):
    assert isclose(a, b, rel_tol=2e-10, abs_tol=2e-10), (a, b)


def coefficients(x):
    h, g = hankel(x)
    d = x**2 * (abs(h) ** 2 + abs(g) ** 2) / 4
    f = d - x * (h * g.conjugate()).real / 4
    pair = (x**2 * (h**2 + g**2) - x * h * g) / 4
    return d, f, pair


def angular(n, t, a, b):
    """Read the three terms of the longitudinal equation on a slice."""
    x = n * t
    h, g = hankel(x)
    f, p = h / sqrt(8), -x * g / sqrt(8)
    longitudinal, momentum, rate = [], [], []
    # All products have degree at most 2n, well below this quadrature order.
    for j in range(32):
        u = phase(2j * pi * n * j / 32)
        shape = a * u + b * u.conjugate()
        field = 2 * (f * shape).real
        velocity = 2 * (p * shape).real
        slope = 2 * (1j * n * f * (a * u - b * u.conjugate())).real
        rate.append(velocity**2 + (t * slope) ** 2)
        longitudinal.append(velocity * field + rate[-1])
        momentum.append(velocity * slope)
    return tuple(fsum(v) / len(v) for v in (longitudinal, momentum, rate))


def metric_tests():
    assert abs(coefficients(1)[2]) > 0.061
    for t in [0.21, 1.0, 1.83, 3.0]:
        for n in (1, 2):
            d, f, g = coefficients(n * t)
            for a, b in [(sqrt(2), 0), (0, 1), (1 + 0.2j, 0.2 + 0.7j)]:
                total = abs(a) ** 2 + abs(b) ** 2
                y, c, rate = angular(n, t, a, b)
                rotated, _, other = angular(n, t, 1j * a, 1j * b)
                close(y, total * f + 2 * (g * a * b).real)
                close((y + rotated) / 2, total * f)
                close((rate + other) / 2, total * d)
                close(c, -n * (abs(a) ** 2 - abs(b) ** 2) / (2 * pi))
        for k in (1, 2):
            first = angular(1, t, sqrt(2 * k), 0)[1]
            second = angular(2, t, 0, sqrt(k))[1]
            close(first + second, 0)
            assert abs(first) > 0.31  # removing harmonic two fails
    print("Angular reconstruction, momentum and phase controls agree")


def clock(k, name, t):
    d1, f1, _ = coefficients(t)
    value = 2 * k * (f1 - coefficients(1)[1])
    speed = 2 * k * d1
    if name == "A":
        d2, f2, _ = coefficients(2 * t)
        value += k * (f2 - coefficients(2)[1])
        speed += k * d2
        ref = 1
    else:
        assert name == "B"
        ref = 1.25
    return value - ref * log(t), speed - ref


def invert(func, left, right):
    a, b = func(left), func(right)
    assert a * b < 0, (left, right, a, b)
    for _ in range(50):
        mid = (left + right) / 2
        if a * func(mid) > 0:
            left = mid
        else:
            right = mid
    answer = (left + right) / 2
    close(func(answer), 0)
    return answer


def prob(t):
    h, _ = hankel(3 * t)
    return exp(-8 / (50 * abs(h) ** 2))


def clock_tests():
    expected = {
        1: (0.705359, 1.904356, 3.223412, 0.087721, 1.841786, 0.248054),
        2: (0.257207, 0.875078, 0.760463, 0.557253, 1.278805, 0.378434),
    }
    naive = []
    for k, target in expected.items():
        turn_a, turn_b = [
            invert(lambda t: clock(k, name, t)[1], 0.01, 4) for name in ("A", "B")
        ]
        assert turn_a < turn_b
        assert clock(k, "A", 1)[1] > 0
        assert (clock(k, "B", 1)[1] > 0) == (k == 2)
        speed_zero = abs(clock(k, "B", 1)[1])
        # Centered bins approaching display zero on the actual matching branch.
        # Integrals in log-area can be calculated exactly from their endpoints.
        bounds = (0.01, turn_b) if k == 1 else (turn_b, 4)
        width = 1e-5
        ends = [
            invert(lambda t: clock(k, "B", t)[0] - c, *bounds) for c in (-width, width)
        ]
        density = abs(log(ends[1] / ends[0])) / (2 * width)
        assert abs(density * speed_zero - 1) < 1e-6
        weighted = abs(clock(k, "B", ends[1])[0] - clock(k, "B", ends[0])[0]) / (
            2 * width
        )
        close(weighted, 1)
        naive.append(density)
        assert round(prob(1), 6) == 0.466171
        bounds = [(0.01, turn_b), (turn_b, 4)]
        zeros = [invert(lambda t: clock(k, "B", t)[0], *b) for b in bounds]
        close(zeros[k - 1], 1)
        other = zeros[2 - k]
        held = invert(lambda t: clock(k, "A", t)[0] - 0.5, turn_a, 4)
        display, speed = clock(k, "B", held)
        match = invert(lambda t: clock(k, "B", t)[0] - display, *bounds[int(speed > 0)])
        close(held, match)
        close(prob(held), prob(match))
        got = (turn_a, turn_b, other, prob(other), held, prob(held))
        assert tuple(round(v, 6) for v in got) == target, got
        print(
            f"k={k} turns {turn_a:.6f}, {turn_b:.6f}, other B zero "
            f"{other:.6f} with probability {prob(other):.6f}"
        )
        print(
            f"A rising at 0.5 matches B {display:.8f} "
            f"with speed {speed:.8f}, power probability {prob(match):.6f}"
        )

    fraction = naive[0] / sum(naive)
    assert 0.21 < fraction < 0.22
    print(
        f"Equal preparation, first-sector share with speed 0.5, without {fraction:.6f}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks")
    metric_tests()
    clock_tests()
