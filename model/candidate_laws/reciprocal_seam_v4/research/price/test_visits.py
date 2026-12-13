"""A changed clock can expose one difference. A contact phase can mimic it."""

from cmath import exp
from itertools import product

import numpy as np
import pytest

from . import visits


def test_two_clock_laws_and_confounded_price():
    ref = visits.signs(0, 0)
    assert abs(ref) > 0.998
    for u, low in product((0, 1 / 6, 1.3), (-1 / 6, 0, 1 / 18)):
        z = visits.signs(u, low)
        assert visits.signs(u, low, local=False) == pytest.approx(ref)
        assert z == pytest.approx(ref * exp(-1j * (low - u) / 6))
        assert z == pytest.approx(visits.signs(0, 0, extra=low - u))
        assert visits.infer(z, ref) == pytest.approx(low - u, abs=1e-12)
        assert visits.signs(u, low + 12 * np.pi) == pytest.approx(z)


def test_sign_precision():
    ref = visits.signs(0, 0)
    report = visits.report()
    radius = report["price_radius"]
    assert 0.016 < radius < 0.018
    eps = report["error_per_sign"]
    noise = [complex(x, y) for x, y in product((-eps, eps), repeat=2)]
    for p in report["comparisons"]:
        z = complex(*p["local"])
        for e, f in product(noise, repeat=2):
            assert abs(visits.infer(z + e, ref + f) - p["inferred"]) < radius
