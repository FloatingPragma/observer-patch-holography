"""Compare registered evolution with reflection, exact return and impulse identities."""

import json
from math import comb, sqrt, sin
import numpy as np
import pytest

from . import inside_sign as s


@pytest.fixture(scope="module")
def live():
    def same(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                same(x[k], y[k])
        elif isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                same(a, b)
        elif x is None or isinstance(x, str):
            assert x == y
        else:
            np.testing.assert_allclose(x, y, atol=1e-9, rtol=0)

    result = s.report()
    same(result, json.loads(s.OUT.read_bytes()))
    tails = json.loads(s.t.OUT.read_bytes())
    assert result["manifest_sha256"] == tails["manifest_sha256"]
    assert result["holders"] == 104
    np.testing.assert_allclose(result["clicks"], tails["panels"][0]["clicks"])
    assert result["gain_squared"] == pytest.approx(tails["reference_determinant"])
    return result


def test_reflection_and_phase_sign(live):
    def c(k):
        return comb(2 * k, k) / 4**k

    for row, N in zip(live["comparisons"], s.t.CLOCKS, strict=True):
        n = row["sweeps"]
        assert n == N // 16 and n % 4 == 0
        scale = 2 * N**2 * np.prod(live["clicks"]) / live["gain_squared"]
        w = -(c(n // 2) ** 2) / (2 * (n - 1))
        w50 = -(1 - 1j) * c(n // 4) ** 2 * c(n // 2) / (8 * (n - 1))
        expected = w + (np.exp(1j * np.array(live["phase_angles"])) - 1) * w50
        e = s.t.guide.E @ (2 * row["E_plus_XY"] - 1)
        d = s.t.guide.D @ (2 * row["D_plus_XY"] - 1)
        actual = (e[:, 0] + 1j * e[:, 1]) * (d[0] + 1j * d[1])
        np.testing.assert_allclose(actual, expected, atol=2e-14, rtol=0)
        assert row["unperturbed_z"] == pytest.approx(0, abs=1e-10)
        for tap in ("at_50", "at_51"):
            assert row[tap]["slope"] == pytest.approx(2 * scale * w50.real, abs=2e-9)
        for tap in ("at_33", "opposite_pair"):
            assert abs(row[tap]["slope"]) < 2e-9
        assert max(abs(row["at_33"]["response"])) < 1e-10
        assert min(abs(row["opposite_pair"]["response"])) > 0.0008
        assert row["ratio"] == pytest.approx(c(n // 4) ** 2 / (4 * c(n // 2)))
        assert abs(row["ratio"] - 1) > 0.83


def test_resolution(live):
    u, e = 5e-10, 1e-7
    dh = 2 * ((4 + 4 * sqrt(2)) * u + 16 * sqrt(2) * u**2)
    x, y = live["clicks"]
    bound = (
        2
        * max(s.t.CLOCKS) ** 2
        / live["gain_squared"]
        * ((x + e) * (y + e) * dh + ((x + y) * e + e**2) * 0.0002)
    )
    assert bound < 0.00045
    assert bound / sin(s.ANGLE) < 0.046
    for row in live["comparisons"]:
        for tap in ("at_50", "at_51", "at_33", "opposite_pair"):
            assert max(abs(row[tap]["h"])) < 0.0002
        assert row["at_50"]["slope"] < -8
