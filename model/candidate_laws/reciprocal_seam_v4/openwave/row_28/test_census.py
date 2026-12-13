"""Direct high precision clocks and independent model-level normalization."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
from math import ceil, floor
from shutil import copyfile

import pytest

from model import cosmology
from model.candidate_laws.reciprocal_seam_v4.openwave.row_28 import census as lab


def test_conditions_and_normalizations():
    data = lab.read()
    assert data == json.loads(lab.RECORD.read_bytes())
    p = data["primary"]
    assert p["proper_lapse_measured"] is p["horizon_area_measured"] is None
    theory = data["if_screen_is_horizon"]
    other = cosmology.postdictions(matter_fraction=None)
    assert other["level"] == p["level"] and theory["cells"] == 5 * 2**406
    for ours, theirs in (
        ("radius_m", "horizon_radius_m"),
        ("lambda_m_inverse_square", "Lambda_m_minus_2"),
        ("vacuum_rate_per_s", "H_Lambda_per_second"),
        ("acceleration_per_s2", "vacuum_acceleration_per_second2"),
    ):
        ratio = D(theory[ours]) / other["conditional_vacuum"][theirs]
        assert abs(ratio - 1) < D("1e-12")
    lower, upper = lab.pi_bounds()
    assert lower < F(cosmology.PI) < upper


def test_source_tamper(tmp_path):
    for name in ("manifest.json", "registration.json", "level202-central.json"):
        copyfile(lab.ROOT / name, tmp_path / name)
    p = tmp_path / "level202-central.json"
    altered = json.loads(p.read_bytes())
    altered["closure_certified"] = True
    p.write_text(json.dumps(altered))
    with pytest.raises(ValueError, match="level202-central"):
        lab.shared(tmp_path)


def test_independent_optical_time_and_counter():
    trial = lab.read()["conditional_integer_test"]
    with localcontext() as ctx:
        ctx.prec = 175
        k = 4 * cosmology.PI / (5 * 2**406 * cosmology.PIXEL_AREA)
        b = (4 / k) ** (D(1) / 3)
        n = ceil(b)
        assert D(n) - D(".083") < b < n
        assert trial["minimum_centre_budget"] == 3 * n + 2
        for j, row in enumerate(trial["designs"]):
            r = lab.dec(F(row["radius_over_ell"]))
            m = row["emission_interval"]
            for col, mult in (("screen_losses", 1), ("larger_losses", 4)):
                root = (k / mult).sqrt()
                y = root * r
                t = ((1 + y) / (1 - y)).ln() / root
                d = m * (1 - (1 - y**2).sqrt())
                assert m + t < row["centre_budget"]
                assert [floor(d), ceil(d)] == row[col]
                if j == 1 and mult == 1:
                    assert m + t > row["centre_budget"] - 1
            assert set(row["screen_losses"]).isdisjoint(row["larger_losses"]) == (
                j != 0
            )


def test_less_sensitive_setting():
    # Allow ±1% in the surveyed radius and K separately, with more return time.
    lo, hi = lab.pi_bounds()
    m = 10**41
    for scale, out in ((1, [4, 5]), (4, [1, 2])):
        k = (
            4 * lo * F(99, 100) / (scale * lab.CELLS * lab.PIXEL),
            4 * hi * F(101, 100) / (scale * lab.CELLS * lab.PIXEL),
        )
        for r in (99 * 10**39, 101 * 10**39):
            assert lab.observed_losses(m, r, k, 303 * 10**39) == out
