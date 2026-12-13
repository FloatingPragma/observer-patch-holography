"""Native contacts, exact degeneracies and a discriminating coherent control."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import end_sign, weigh_wait as m

RECEIPT = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_regenerate_partial_bank():
    check(m.read(), RECEIPT)
    plus, minus = RECEIPT["alternatives"]
    assert plus["sign"] == 1 and plus["compatible"]
    assert minus["sign"] == -1 and not minus["compatible"]
    a, b = plus["active_minus_wait"]
    assert -1.86e-5 < a < 0 < b < 1.86e-5
    a, b = minus["active_minus_wait"]
    assert a < -pi / 2 < b and minus["expected"][1] < 0.114
    assert RECEIPT["common_price"] is RECEIPT["rest_energy"] is None
    assert RECEIPT["measured"][0] > 0.637
    fit, ends = RECEIPT["fit"], RECEIPT["ends"]
    assert not m.overlap(fit, dict(ends, **{"0": ends["-1"]}), 1)


@pytest.mark.parametrize("f", [-1, 0])
def test_price_alias_and_controls(f):
    _, links = m.staggered.wiring()
    s, pos, _ = m.staggered.book(links, f)
    z = (-1.0) ** np.arange(len(pos))
    g = pi / 4
    d = (6 * f + 9) / 108
    u = m.sweep(s, pos, g, d, 0)
    native = m.tomography.native(s, pos)
    phase = native[0, 0] / u[0, 0]
    np.testing.assert_allclose(native, phase * u, atol=1e-13, rtol=0)
    p, b = m.calibration.local(g, d)
    for delta in (0.0, 0.798, -1.191):
        v = m.sweep(s, pos, g, d, delta)
        w = m.sweep(s, pos, g, -d, -2 * g - delta)
        np.testing.assert_allclose(w, z[:, None] * v.conj() * z, atol=1e-13, rtol=0)
        shift = m.sweep(s, pos, g, d, delta + 2 * pi, 0.4743)
        np.testing.assert_allclose(shift, np.exp(-6j * 0.4743) * v, atol=1e-13, rtol=0)
        for power in (1, 2):
            assert abs(np.linalg.matrix_power(v, power)[12, 12]) ** 2 == pytest.approx(
                abs(np.linalg.matrix_power(u, power)[12, 12]) ** 2, abs=1e-13
            )
        assert abs((v @ v)[0, 0]) ** 2 == pytest.approx(
            end_sign.endpoint(p, g + delta, b, d, 1), abs=1e-13
        )
        real, imag = m.tomography.launches(len(pos))[:, len(pos) : len(pos) + 2].T
        np.testing.assert_allclose(abs(v @ imag), abs(w @ imag), atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            abs(v @ real),
            abs(w @ ((np.eye(len(pos))[0] - np.eye(len(pos))[1]) / sqrt(2))),
            atol=1e-13,
            rtol=0,
        )
        if delta == 0 and f == -1:
            assert abs((v @ real)[0]) ** 2 - abs((w @ real)[0]) ** 2 > 0.52
