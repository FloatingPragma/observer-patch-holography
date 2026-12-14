"""Independent phase, clock and monotone finite-interval controls."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import phase_range as p


def test_record():
    data = p.read()
    stored = json.loads(p.OUT.read_bytes())
    for key in data:
        if key != "synthetic_varying_lapse":
            assert stored[key] == data[key]
    for row, ref in zip(
        data["synthetic_varying_lapse"], stored["synthetic_varying_lapse"], strict=True
    ):
        x = row["coordinate"]
        r = x * (1 + 0.4 * x**2 * (1 - x**2))
        a = 0.94 + 0.06 * x**2
        for key, val in row.items():
            if isinstance(val, dict):
                for label, z in val.items():
                    np.testing.assert_allclose(z, ref[key][label], rtol=0, atol=1e-11)
            else:
                np.testing.assert_allclose(val, ref[key], rtol=0, atol=1e-11)
        np.testing.assert_allclose(row["recovered"]["radius"], r, rtol=0, atol=1e-11)
        assert abs(row["recovered"]["dV_over_4pi_dy"] - r**2 / a) < 1e-11
        np.testing.assert_allclose(
            row["reused_phase_delay"]["radius"], x, rtol=0, atol=1e-11
        )
        bad = np.array(row["radial_per_dx"]) * [1, 1.01, 1]
        with pytest.raises(ValueError, match="inconsistent radius across bands"):
            p.point(np.array(data["frequencies"]), row["angular"], bad)


@pytest.mark.parametrize(
    "rates", [[1], [1, 2, 3, 4], [0, 2, 1], [1, 2, np.nan], [1, np.inf, 1]]
)
def test_invalid_rates(rates):
    with pytest.raises(ValueError, match="three finite positive"):
        p.point([], [], rates)


def test_exact_intervals():
    flat, stretched = [p.finite(lam, 64) for lam in (F(0), F(2, 5))]
    assert (
        F(flat["interval"][1])
        < F(1071, 1000)
        < F(1145, 1000)
        < F(stretched["interval"][0])
    )
    for row in (flat, stretched):
        lo, hi = map(F, row["interval"])
        assert lo < F(row["shape"]) < hi
        lam = float(F(row["lam"]))
        v = quad(lambda x: 3 * x**2 * (1 + lam * x**2 * (1 - x**2)) ** 3, 0, 1)[0]
        assert abs(v - float(F(row["shape"]))) < 1e-13
    with pytest.raises(ValueError):
        p.bounds([F(0)])


def test_one_percent_per_increment():
    upper = F(p.finite(F(0), 64)["interval"][1])
    lower = F(p.finite(F(2, 5), 64)["interval"][0])
    assert upper * F(101, 100) ** 3 < F(1103, 1000)
    assert lower * F(99, 100) ** 3 > F(1111, 1000)


def test_conformal_control():
    # Radius, proper distance, lapse and time per local sweep change together.
    def measures(C):
        x = F(1, 2)
        r, dl, N, tau, pitch = C * x, C, C, C, 1 / C
        return (pitch * r, pitch * dl, tau / N, dl / N, r / N), r**2 * dl

    base, v = measures(F(1))
    same, other = measures(F(43, 40))
    assert same == base
    assert other / v == F(43, 40) ** 3
