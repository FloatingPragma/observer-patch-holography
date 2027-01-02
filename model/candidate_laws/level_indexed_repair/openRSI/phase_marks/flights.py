"""Synthetic phase-tagged flights. All interval endpoints are rational."""

from fractions import Fraction as F
from itertools import product


def primitive(t):
    # G(t) = 8 tanh(t/8) for F(t) = cosh(t/8), 0 <= t <= 8.
    x = F(t, 4)
    assert 0 <= x <= 2
    term = total = F(1)
    for n in range(1, 25):
        term *= x / n
        total += term
    top = total + term * x / 25 / (1 - x / 26)
    return tuple(8 * (v - 1) / (v + 1) for v in (total, top))


def residual(u, t, sender, receiver):
    lo, hi = primitive(u)
    a, b = primitive(t)
    price = F(u * t, t - u)
    return receiver * a - sender * hi - price, receiver * b - sender * lo - price


def verify_flights(a, b, ticks):
    ratios = []
    for i, n in enumerate(ticks, start=1):
        sender, receiver = (a, b) if i % 2 else (b, a)
        lo, hi = F(n, 10**6), F(n + 1, 10**6)
        assert i < lo < hi < i + 1
        assert residual(i, lo, sender, receiver)[1] < 0
        assert residual(i, hi, sender, receiver)[0] > 0
        ratios.append((lo / i, hi / i))
        if a == b and i == 1:  # Simultaneous reverse emission gives the same root.
            assert residual(i, lo, receiver, sender)[1] < 0
            assert residual(i, hi, receiver, sender)[0] > 0
    # First and third flights have the same direction. A flat affine pilot
    # with two inertial probes would require a common receipt / send ratio.
    assert ratios[0][1] < ratios[2][0]
    print("A_B, A_C", a, b, "lower receipt ticks at 1e-6", ticks)


def signs(n, budget):
    # Finite part of the root count. v is the sign of D at each B endpoint.
    for v in product((-1, 0, 1), repeat=n):
        w = tuple((-1) ** i * x for i, x in enumerate(v))
        # One derivative root per zero integral, one D root per zero block.
        derivative = w.count(0)
        difference = sum(x == 0 and (i == 0 or v[i - 1] != 0) for i, x in enumerate(v))
        derivative += sum(a * b < 0 for a, b in zip(w, w[1:]))
        difference += sum(a * b < 0 for a, b in zip(v, v[1:]))
        assert derivative + difference >= n - 1
        assert max(derivative, difference) > budget


def check():
    signs(6, 2)
    signs(4, 1)
    verify_flights(
        260, 256, (1073686, 2116737, 3237349, 4256331, 5453562, 6444910, 7771487)
    )
    verify_flights(256, 256, (1065038, 2133435, 3208699, 4294645))

    a, b = 260, 256
    gamma2 = F((1 + a + b) ** 2, 4 * a * b)
    speed2 = 1 - 1 / gamma2
    # v cos(theta) = 1 - (omega_C/omega_B)/Gamma.
    longitudinal = 1 - F(2 * a, 1 + a + b)
    assert F(a, b) == F(65, 64)
    assert speed2 == F(1049, 517**2)
    assert longitudinal == F(-3, 517)
    # Flat case G(t)=t and A_B=A_C=2 gives t=2u.
    for u in (1, 3, 9):
        t = 2 * u
        assert 2 * t - 2 * u == F(u * t, t - u)
    print("Both phase panels, flat control, launch readings and sign counts passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
