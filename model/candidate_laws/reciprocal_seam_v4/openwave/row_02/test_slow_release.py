"""Check independent currents, the finite bound and the high-momentum control."""

import json
from math import acos, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from . import slow_release as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    m.check(m.read(), DATA)
    first, second = (DATA["panels"][k] for k in ("-1", "0"))
    assert first["speed"][0] > second["speed"][1]
    assert first["kinetic_error_upper"] < 9.86e-6
    assert second["kinetic_error_upper"] < 3.74e-7
    assert DATA["absolute_rest_energy"] is None
    for row in (first, second):
        assert row["effective_rest"][1] < row["half_gap"][0]
        for c in row["checks"]:
            a, b = c["fit"]
            if c["k"] <= m.LIMIT:
                assert c["overlaps_with_allowance"]
                assert not (a - c["error_upper"] - 1e-6 <= c["marked"] <= b + 1e-6)
                if c["k"] == m.LIMIT:
                    assert not c["overlaps_fit"]
            else:
                assert a - c["observed"][1] > 0.12 and c["error_upper"] is None


@pytest.mark.parametrize("f", [-1, 0])
def test_independent_sweep_and_remainder(f):
    row = DATA["panels"][str(f)]
    # Use the registered rates to check the inference. They are absent from infer().
    d = (6 * f + 9) / 108
    w = hypot(pi / 4, d / 2)
    p = (pi * sin(w) / (4 * w)) ** 2
    b = 2 * (d + np.angle(complex(cos(w), d * sin(w) / (2 * w))))
    a = (1 - p) * cos(b)
    delta = acos(a + p)
    mass = sin(delta) / p
    h = sqrt(1 - (a - p) ** 2) / p
    inv = 1 + mass**2 / 12 + h**2 / 4
    assert row["effective_rest"][0] < mass / inv < row["effective_rest"][1]
    assert inv < 1 + (mass + h) ** 2 / 4
    for k in np.linspace(0.001, m.LIMIT, 100):
        omega = acos(a + p * cos(k))
        v = p * sin(k) / sin(omega)
        fit = k / sqrt(mass**2 + inv * k * k)
        energy = (sqrt(mass**2 + inv * k * k) - mass) / inv
        err = m.predict(row, k)["error_upper"]
        assert -1e-12 < fit - v <= err
        assert -1e-13 < energy - (omega - delta) <= row["kinetic_error_upper"]
    # Completely different absolute rest costs, identical kinetic phases.
    for cost in (-13.0, 0.0, 1e4):
        assert (cost + omega) - (cost + delta) == pytest.approx(
            omega - delta, abs=3e-12
        )
