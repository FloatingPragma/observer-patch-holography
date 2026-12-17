"""Consistency and nonidentification controls for the two-launch comparison."""

import json
from fractions import Fraction as F

import numpy as np
import sympy as sp

from . import commutator as c
from . import relaunch


def test_generic_coefficient():
    m, n, b, t = sp.symbols("m n b t")
    (u, f), (w, g) = [c.jet(word, m, n, b, t) for word in c.WORDS]
    assert sp.cancel(u - w) == 0
    assert sp.cancel(f - g - c.coefficient(m, n, b, t)) == 0
    assert c.coefficient() == F(5733, 6400000)
    a, z = sp.symbols("a z")
    (u, f), (w, g) = [c.jet(word, k1=a, k2=z) for word in c.WORDS]
    assert u == w == F(69, 80)
    assert sp.simplify(f - g - (2184273 * a - 1954953 * z) / 256000000) == 0


def test_retiming_and_flat():
    for scale, warp in ((1.0, 0), (1.3, 0.2), (0.7, -0.15)):
        for k in (-1, 0, 1):
            exact = k * float(c.coefficient()) * scale**2
            sample = c.pulse_delta(0.001, k, scale, warp)
            assert abs(sample - exact) < 4e-7
            if not k:
                assert abs(sample) < 1e-8


def test_calibrated_readings():
    bank = c.forecasts()
    assert max(abs(v / c.RATE - 1) for v in bank["reference_rate"]) < 7e-6
    assert 4 * (c.EPS / 28) ** 2 < 4e-6
    target = 2 * c.A * c.EPS / 7
    for role, expect in zip(
        c.ROLES, (target, target, target / 2, 2 * target), strict=True
    ):
        row = bank["conditional_half_contrast"][role]
        for name in ("centre", "transverse"):
            value, err = row[name]
            assert abs(value - expect) < err < 4e-7
        for (value, err), axis in zip(row["four_secants"], c.AXES, strict=True):
            ideal = (
                c.A
                * np.sqrt(1 - axis @ axis)
                * (1 / 6 - (relaunch.P[1:] @ axis) ** 2)
                / 7
            )
            assert abs(ideal * expect / target - value) < err
    # Compare direct clock counts to the angle counts with a distinct reading.
    data = c.forecast.load("marks.json")["rest"]
    for index in range(4):
        for arm in data[index]:
            clock = arm["clock"]
            s2 = 1 if index == 0 else c.S**2
            rate = c.forecast.m.N / clock["pairs"]
            angular = sum(arm["angle"]["signs"]) / c.forecast.m.N
            assert abs(2 * rate**2 / s2 - angular) < 1e-7


def test_no_static_cone_link():
    h0 = c.A / 42
    sky = h0 * c.S * (1 - 2 * c.R**2)
    static = sky + (1 - c.R**2) * (sky - h0) / c.R**2
    assert abs(static + 33 * h0 / 40) < 1e-14
    value, width = c.forecasts()["static_cone_secant"]
    assert abs(value - static) < width < 6e-7
    assert value + width < 0 < 4 * h0 * (1 + 2 * c.R**2)
    s = sp.symbols("s", positive=True)
    assigned = (s * (2 * s**2 - 1) - s**2) / (1 - s**2)
    assert sp.cancel(assigned + s * (1 + 2 * s) / (1 + s)) == 0
    radial = sp.symbols("z")
    relative = sp.sqrt(1 - radial) * (1 - 2 * radial)
    assert sp.limit(
        relative + (1 - radial) * (relative - 1) / radial, radial, 0
    ) == -sp.Rational(3, 2)


def test_two_launches_curved_worldlines():
    receipts = json.loads((c.HERE / "commutator.json").read_text())
    linear = receipts["action_first_order"]
    exact = linear / (1 - linear**2)
    errors = []
    for row in receipts["anisotropic_control"]:
        x = row["x"]
        errors.append(abs(row["signed"] - exact))
        for label, sign in (("plus", 1), ("minus", -1)):
            axes = np.array(row[label])
            if x == 0.1:
                numerator = (axes[0] + axes[1] - 2 * axes[2]) * x**3
                assert sign * numerator > 7e-10 > 8 * 8e-11
            wanted = 1 - sign * linear * (1 - relaunch.P[1:] ** 2)
            assert max(abs(axes / float(c.coefficient()) - wanted)) < 0.14 * x**2
    assert errors[2] < 2e-7 and errors[2] < errors[1] / 3 and errors[1] < errors[0] / 3
    background = relaunch.survey(0.05, 0.0)
    assert abs(relaunch.contrast(background)) < 1e-7
    assert abs(background[0] - c.pulse_delta(0.05, 1)) < 1e-9
