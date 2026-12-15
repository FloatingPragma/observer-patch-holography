"""Stationary metric and detector controls. No observed v4 geometry is assumed."""

from math import asinh, atanh, exp, log, sinh, sqrt, tanh

from scipy.integrate import quad
from scipy.optimize import brentq

U, W, V = 0.25, 0.375, 0.5
LEFT, RIGHT = 0.249, 0.501
ELL = 0.005


def q(r):
    return sqrt(1 - r**2)


def x(r):
    return atanh(r) - atanh(W)


def weight(r):
    return r**2 / q(r)


def density(r):
    return r * (1 + r**2) / (1 - 2 * r**2) ** 2.5


def atom(r):
    return q(r) ** 2 / (2 * (1 - 2 * r**2) ** 1.5)


TOTAL = atom(U) + atom(V) + quad(density, LEFT, RIGHT)[0]


def measure(t, mode="both", deadline=0, clip=True, timing=0, clock=0, edge=0):
    """Direct volume/4π and mean of the two scores (gate failure, success)."""
    k = 1 + t if mode != "hidden" else 1
    origin = asinh(k * W / q(W))

    def geometry(r):
        rate = r - W
        if mode == "hidden":
            rate = 1e6 * ((r - U) * (r - W) * (r - V)) ** 2
        lapse = q(r) * exp(t * rate)
        radius = lapse * sinh(origin + k * x(r)) / k
        return lapse, radius

    def find(target):
        r = brentq(lambda r: geometry(r)[1] - target, LEFT, RIGHT, xtol=1e-15)
        return x(r)

    a, b = find(U), find(V)

    def label(address):
        return tanh(atanh(W) + address)

    def volume(address):
        lapse, radius = geometry(label(address))
        return lapse * radius**2

    def trial(r):
        lapse, radius = geometry(r)
        z = lapse / q(r) + clock if mode != "hidden" else 1.0
        if deadline:
            # Hyperbolic cosine rule in the optical metric.
            p = (sinh(k * deadline * (1 + timing) / 2) * lapse / (k * radius)) ** 2
            assert 0 < p < 1
            hit = 1 / (deadline**2 * (q(r) / (2 * r)) ** 2)
            mean = (1 - p) * (3 * z - 1) + p * (3 * z - 1 - hit)
        else:
            mean = 3 * z - 1 - (lapse * r / (q(r) * radius)) ** 2
        return TOTAL * weight(r) / density(r) * mean

    lo, hi = (label(a - edge), label(b + edge)) if clip else (U, V)
    assert LEFT < lo < hi < RIGHT
    # Both atom scores and all outside-window scores are zero.
    score = quad(lambda r: trial(r) * density(r) / TOTAL, lo, hi)[0]
    return quad(volume, a, b)[0], score


def test_move_the_radar_window():
    t = 1e-5
    for clip, expected in [(True, -0.025048248), (False, 0.004585553)]:
        plus, minus = measure(t, clip=clip), measure(-t, clip=clip)
        assert abs((plus[0] - minus[0]) / (2 * t) + 0.025048248) < 1e-9
        assert abs((plus[1] - minus[1]) / (2 * t) - expected) < 1e-9
    # At fixed optics a drifting clock gain conceals a genuine volume change.
    plus, minus = measure(t, "hidden", ELL), measure(-t, "hidden", ELL)
    assert plus[0] > minus[0] + 1e-8
    assert abs(plus[1] - minus[1]) < 1e-14


def test_linear_score_and_finite_allowances():
    assert TOTAL < 1.953 and quad(weight, LEFT, RIGHT)[0] < 0.04034
    assert RIGHT**2 * q(RIGHT) < 0.218 and TOTAL * 4 / 8**1.5 < 0.346
    dz, dg, gamma = 0.00013, 0.001, 1e-5
    t = 0.001
    assert exp(0.126 * t) - 1 < dz
    assert 0.24 < tanh(asinh((1 - t) * W / q(W)) + (1 + t) * x(LEFT))
    assert asinh((1 + t) * W / q(W)) + (1 + t) * x(RIGHT) < 0.6
    assert exp(2 * t * 0.6**3 / (3 * 0.24 * (1 - t))) - 1 < dg
    err = ((2 * dg + 3 * dz) ** 2 + (3 + 4 * dz) * dz**2) / (4 * (1 - dg))
    gate = (1 + dg) * gamma * (2 + gamma) + 0.1 * ELL**2 * (1 + gamma) ** 4
    band = 0.436 * (1 + dz) ** 3 / (1 - dg)
    tol = 0.04034 * (err + gate + 3e-5) + 1e-6 * band
    assert tol < 2.62e-6
    for arm in (0, t, -t):
        exact, estimate = measure(arm)
        assert -1e-14 < exact - estimate < 0.04034 * err
        for sign in (-1, 1):
            _, noisy = measure(
                arm,
                deadline=ELL,
                timing=sign * gamma,
                clock=-sign * 1e-5,
                edge=-sign * 1e-6,
            )
            assert abs(noisy - exact) < tol
    assert 0.04034 * (5 + 0.346 * 1.01 / ELL**2) < 566
    n = 10**14
    shot = sqrt(2 * 566 * log(80) / n) + 2 * (3 + 0.346 / ELL**2) * log(80) / n
    assert shot < 7.05e-6
    assert measure(0)[0] - measure(t)[0] > 2 * (tol + shot)
