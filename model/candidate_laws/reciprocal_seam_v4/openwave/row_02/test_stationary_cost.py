"""The same two stocks, two instruments and an independent end-pair check."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import stationary_cost as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def intersects(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])


def test_simulated_stops():
    check(m.read(), DATA)
    assert DATA["absolute_lower_energy"] is None
    for r in DATA["results"]:
        angle = r["angle"]
        d = (6 * r["field"] + 9) / 216
        w = hypot(pi / 4, d)
        assert angle[0] < 2 * w < angle[1]
        price = r["sharp_price"]
        assert price["ratio"][0] < d / (pi / 4) < price["ratio"][1]
        assert (
            price["upper_population"][0]
            < (1 - d / w) / 2
            < price["upper_population"][1]
        )
        assert price["above_minimum"][0] < w - d < price["above_minimum"][1]
        assert (
            m.rates(r["modes"][0]["low"]["lower_B"])[0]
            < (1 - d / w) / 2
            < m.rates(r["modes"][0]["low"]["lower_B"])[1]
        )
        mirror = m.excess(r["sharp"][0], r["first_odd"][::-1], angle)
        assert mirror["above_minimum"][0] < w + d < mirror["above_minimum"][1]
        assert mirror["above_minimum"][0] > price["above_minimum"][1]
        for n, row in zip(DATA["counts"], r["sharp"], strict=True):
            lo, hi = m.rates(row)
            assert lo < (pi * sin(n * w) / (4 * w)) ** 2 < hi
        assert intersects(m.rates(r["sharp"][-1]), r["predicted_17"])
        assert m.rates(r["sharp"][1])[0] > 0.997
        assert m.rates(r["copied_second"])[1] < 0.501
        assert r["continued_triple_second"] < 0.501
        for mode in r["modes"]:
            assert mode["energy"][0] < 2 * w < mode["energy"][1]
            assert mode["low_fidelity_floor"] > 0.999999
            assert mode["high_fidelity_floor"] > 0.999999
            for tag, sign in (("low", 1), ("high", -1)):
                for key, value in (("lower_B", d), ("odd", pi / 4)):
                    lo, hi = m.rates(mode[tag][key])
                    assert lo < (1 - sign * value / w) / 2 < hi
        assert intersects(r["extra_end_price"], r["level1_end_price"])
        assert r["extra_end_price"][0] < 2 * w - pi / 2 < r["extra_end_price"][1]
    assert not intersects(
        DATA["results"][0]["extra_end_price"], DATA["results"][1]["level1_end_price"]
    )


def test_cannot_charge_common_offset_or_infer_sign():
    a, _, b = DATA["owners"]
    for f in (-1, 0):
        s = m.Sector(((a, b),), {a: 5, b: 0}, (f,))
        ref = m.Sector(((a, b),), {a: 5, b: 0}, (-3 - f,))
        for n in (1, 2, 17):
            np.testing.assert_allclose(
                abs(s.evolve(n)), abs(ref.evolve(n)), atol=1e-13, rtol=0
            )
        e, v = np.linalg.eigh(s.hamiltonian)
        _, other = np.linalg.eigh(ref.hamiltonian)
        assert abs(v[0, 0]) ** 2 > 0.5 > abs(other[0, 0]) ** 2
        assert np.diff(np.linalg.eigvalsh(s.hamiltonian + 13 * np.eye(2)))[
            0
        ] == pytest.approx(e[1] - e[0])
    with pytest.raises(ValueError, match="Unresolved"):
        m.gap([0, m.pair.TRIALS], [0, m.pair.TRIALS])


def test_certification_for_mixed_inputs():
    rng = np.random.default_rng(123)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    for _ in range(40):
        y = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        rho = y @ y.conj().T
        rho = rho / rho.trace()
        g, d = pi / 4, 1 / 24
        n = (g * x + d * z) / hypot(g, d)
        row = {}
        for key, axis in (("lower_B", z), ("odd", x)):
            p = (1 - (rho @ axis).trace().real) / 2
            h = round(float(p) * m.pair.TRIALS)
            row[key] = [h, m.pair.TRIALS - h]
        for sign in (-1, 1):
            bound = m.certify(row, sign, [g, g], [d, d])
            truth = (1 + sign * (rho @ n).trace().real) / 2
            assert 0 <= truth - bound < 1e-6
