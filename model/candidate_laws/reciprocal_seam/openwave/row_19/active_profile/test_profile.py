"""Archive-free checks of the arithmetic, controls and shell envelopes."""

from fractions import Fraction as Q
import json
from math import isclose

from model.candidate_laws.reciprocal_seam.openwave.row_19.active_profile import horizon, measure, optical

HERE = measure.HERE
C_KMS, MAS_RAD = optical.C_KMS, optical.MAS_RAD
forecast, fraction = optical.forecast, optical.fraction


def test_optical_bounds_and_sign_change():
    # With b=1 and c=2 the innermost mass is 3. An unlocated mass of 4
    # may sit just beyond 1 or as far away as 2. Both extrema are sharp.
    result = forecast([(Q(1), 3, 3), (Q(2), 7, 7)], Q(1), Q(2))
    unit = 4 * MAS_RAD / C_KMS**2
    assert isclose(result["absolute_inner_lower_mas"], (3 + 4 * fraction(1, 2)) * unit,
                   abs_tol=1e-9)
    assert isclose(result["sheet_free_upper_mas"], 7 * (1 - 1/4) * unit, abs_tol=1e-9)
    for radius in (2, 3, 17, 10**5):
        assert fraction(1, radius) - fraction(2, radius) / 4 < 0
    assert "infeasible_by_kpc" in forecast([(1, 5, 7), (2, 2, 4)], 1, 2)


def test_thin_outer_annulus_forces_negative_contrast():
    # A positive shell well beyond the inner aperture can reverse the sign.
    result = forecast([(Q(1), 0, 0), (Q("1.95"), 0, 0), (Q(2), 7, 7)], Q(1), Q(2))
    assert result["sheet_free_upper_mas"] < 0


def test_translation_invariance_eliminates_only_the_named_prices():
    data = json.loads((HERE / "translations.json").read_text())
    forced = {0}
    for _ in range(15):
        for row in data["classes"]:
            prices = set(row["price_ids"][:3])
            if forced & prices:
                forced |= prices
    assert forced == set(range(15)) - {7}
    assert sum(row["windows"] for row in data["classes"]) == 176
    assert sum(row["windows"] for row in data["classes"] if 7 in row["price_ids"]) == 2
    result = data["preparation_invariant"]
    assert len(result["aligned"]) == 8
    assert sum(Q(x["price_bits"]) ** 2 for x in result["aligned"]) / 132 == Q(1, 264)
    assert result["archive_response_bits"] == "0"


def test_optimal_bit_compared_with_independent_reports():
    raw = json.loads((HERE / "receipt.json").read_text())
    distribution = {0: Q(1)}
    for row in raw["composition"]:
        # Direct symmetric random walk. A nonzero step has probability 2/33.
        distribution = {
            k: sum(distribution.get(k - d, 0) * p for d, p in
                   [(-1, Q(1, 33)), (0, Q(31, 33)), (1, Q(1, 33))])
            for k in range(min(distribution) - 1, max(distribution) + 2)
        }
        slope = sum(abs(k) * p for k, p in distribution.items()) / 4
        assert slope == Q(row["one_bit_slope_bits"])
    panel = raw["level202_both_cuts"]["archive_conditioned_assay"]
    down, base, up = panel["arms"]
    for part in (down, base, up):
        assert sum(Q(k) * n for k, n in part["prices"].items()) == 1
    assert Q(up["mean_relative_price_bits"]) - Q(down["mean_relative_price_bits"]) == Q(1, 176)
    assert Q(up["mean_contact_energy"]) - Q(down["mean_contact_energy"]) == Q(31, 352)


def test_thermal_price_and_generous_shear_control():
    data = horizon.run()
    benchmark = data["thermal"]
    scale = benchmark["horizon_acceleration_m_s2"]
    cases = benchmark["cases"]
    assert isclose(cases["whole_bit"]["upper_acceleration_m_s2"], scale / 528)
    assert isclose(cases["only_charge_the_sign"]["upper_acceleration_m_s2"], scale / 32)
    # Distinct spacing or price assignments need to be distinguishable
    # by the same shear calculation.
    for survey in data["surveys"].values():
        floor = survey["two_error_floor_m_s2"]
        assert scale / 32 < floor < scale
        assert all(x["gap_in_statistical_errors"] > 2 for x in survey["tests"].values())
        assert abs(survey["cross_mean_esd"]) < survey["propagated_statistical_error"]
        assert isclose(sum(survey["positive_weights"]), 1.0)
