"""Independent quadrature, extremizing local profiles and an endpoint control."""

from fractions import Fraction as F
import json

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad

from . import middle_error as me

U, W, V = map(float, (me.U, me.W, me.V))
DATA = json.loads(me.OUT.read_bytes())


def weight(r):
    return 1 / ((1 - r * r) * (1 + 10 * r * (1 - r * r)))


def test_receipt_and_monotone_ratios():
    assert me.report() == DATA
    assert (1 - me.V**2) * (1 + 10 / me.c(me.U)) > F(5, 2)
    assert (1 - me.U**2) * (1 + 10 / me.c(me.V)) < F(11, 2)
    # Right band's log tail dominates both tau and 1/b+gamma/r.
    lower = (1 - me.V**2) * (1 + 10 / me.c(me.W))
    upper = (1 - me.W**2) * (1 + 10 / me.c(me.V))
    assert lower / upper / (me.V - me.W) > 6
    log_tau = me.GAMMA * (1 - 3 * me.W**2) * me.c(me.W) ** 2 / me.tau(me.W)
    assert log_tau + 1 / me.W < 6
    assert 2 * me.V / (1 - me.V**2) < 6
    for row in DATA["trims"].values():
        lft, rgt = [float(F(a)) for a in row["radii"]]
        tails = [
            quad(weight, U, lft)[0] / quad(weight, U, W)[0],
            quad(weight, rgt, V)[0] / quad(weight, W, V)[0],
        ]
        for value, (a, b) in zip(tails, row["tail_weights"], strict=True):
            assert a / DATA["scale"] <= value <= b / DATA["scale"]
        for lo, hi in row["m"] + row["release"]:
            assert hi - lo == 1


def pulse(a, width, material, bounds):
    # f rises smoothly by one. Use m'=r(1-r²)f', h'=-16 f'/9
    # to saturate the moving sign, or m'=0, h'=f' for the other sign.
    t = Polynomial([0, 1])
    s = Polynomial([a, width])
    density = 30 * t**2 * (1 - t) ** 2
    f = density.integ()
    m = (density * s * (1 - s * s)).integ() if material else Polynomial([0])
    gain = -16 / 9 if material else 1.0

    def y(r):
        return min(1.0, max(0.0, (r - a) / width))

    def mass(r):
        return m(y(r))

    def lapse(r):
        return gain * (f(y(r)) - f(y(W))) + me.c(W) * mass(W) - me.c(r) * mass(r)

    def release(r):
        cprime = (3 * r * r - 1) * me.c(r) ** 2
        variation = (
            gain * density(y(r)) / width
            - cprime * mass(r)
            - me.c(r) * m.deriv()(y(r)) / width
        )
        return (1 - r * r) * variation + 2 * mass(r) / (1 - r * r)

    def integrate(fun, lo, hi):
        return quad(
            fun, lo, hi, points=[p for p in (a, a + width) if lo < p < hi], epsabs=1e-12
        )[0]

    def reading(lo, hi):
        duration = integrate(
            lambda r: (me.c(r) * mass(r) - lapse(r)) / (1 - r * r), lo, hi
        )
        tag = integrate(lambda r: (weight(r) + 1 / (1 - r * r)) * lapse(r), lo, hi)
        return (duration + tag) / integrate(weight, lo, hi)

    left, right = reading(U, W), reading(W, V)
    assert right > left and abs(lapse(W)) < 1e-12
    centre = (left + right) / (2 * float(me.L))
    lo, hi = bounds
    avg = integrate(release, lo, hi) / (1 / lo - 1 / hi)
    return (np.array([mass(lo), mass(hi), avg]) - centre) / (right - left)


def test_sharp_constants():
    limits = [(-1.164, 0.731, -8.310, 2.480), (-0.484, 0.363, -5.039, 1.943)]
    for trim, coarse in zip(("1/32", "1/16"), limits, strict=True):
        row = DATA["trims"][trim]
        lr = [float(F(a)) for a in row["radii"]]
        bounds = (np.array(row["m"] + row["release"]) / DATA["scale"]).mean(1)
        assert np.all((np.array(coarse) - bounds) * [1, -1, 1, -1] < 0)
        eps = 1e-6
        left, _, minimum = pulse(lr[0], eps, True, lr)
        _, right, _ = pulse(lr[1] - eps, eps, True, lr)
        _, _, maximum = pulse(lr[0], eps, False, lr)
        residual = (np.array([left, right, minimum, maximum]) - bounds) * [1, -1, 1, -1]
        assert np.all((residual >= 0) & (residual < 0.0003))


def test_no_full_band_upper_limit():
    rough = pulse(U, 0.001, False, (U, V))[2]
    fine = pulse(U, 0.0001, False, (U, V))[2]
    assert fine > 9 * rough > 100
