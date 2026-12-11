"""Independent checks of the signed recovery source and gravity controls."""

from fractions import Fraction as Q
import json
from math import isclose, sqrt
from pathlib import Path

import pytest

from model.candidate_laws.reciprocal_seam.openwave.experiments.modular_shell_response import rings
from model.candidate_laws.reciprocal_seam.openwave.experiments.shared_source_closure.deep_curves import shape_witness


HERE = Path(__file__).resolve().parent


def test_charge_from_the_frozen_predictor():
    s = json.loads((HERE / "retained-records.json").read_bytes())
    r = s["signed_recovery"]
    d1, d2 = (s["native_messages"][k] for k in ("interior", "exterior_charge"))
    n1, n2 = 2*d1["histories"]-d2["histories"], d2["histories"]-d1["histories"]
    assert (n1, n2) == (256, 400)
    assert Q(r["ordinary_frozen_error"]) == Q(n2, n1+2*n2)
    table = {Q(k): Q(v) for k, v in r["reweighted_bank_errors"].items()}
    error_slope = (table[1]-table[-1])/2
    positive = Q(d1["entropy_derivative_log_coefficients"]["2"])
    scores = {Q(k): n for k, n in r["directions_by_charge_in_ln2"].items()}
    assert sum(scores.values()) == r["tested_openings"] == 132
    assert sum(q*n for q, n in scores.items()) == 0
    assert min(scores) < 0 < max(scores)
    assert -2*error_slope == positive == Q(1, 66)
    for reading in s["retention"]:
        p = Q(reading["retention"])
        for label, missing in (("one", 1-p), ("duplicate", 1-p), ("independent", (1-p)**2)):
            item = reading[label]
            j = Q(item["entropy_derivative_log_coefficients"].get("2", "0"))
            assert j == positive*missing
            assert Q(item["ordinary_optimal_charge_error"]) == 25*j


def test_dust_release_and_null_instruments():
    dust = json.loads((HERE / "gravity-chain.json").read_bytes())["spherical_dust_control"]
    blank, ordinary, held, blind, light_blind = (dust["clock_and_release_mass_lengths"][k] for k in
        ("blank", "ordinary", "held", "both_collar_blind", "light_alone_collar_blind"))
    assert blank == [0, 0] and ordinary == blind
    assert light_blind == [ordinary[0], held[1]]
    for s in dust["recovery_to_release"].values():
        n00, n01, n10, n11 = s["posted_counts"]
        total = n00 + n01 + n10 + n11
        # The frozen decoder fails on equal bits. Only the held preparation
        # has coincidences, and both single rates remain frozen.
        assert Q(s["held_error"]) == Q(n00+n11, total)
        excess = (Q(s["held_error"])-Q(s["ordinary_error"]))/2
        assert excess == Q(n11, total)
        for measurement in s["releases"]:
            r = measurement["radius"]
            predicted = -excess / (4*r*r)
            lo, hi = map(Q, measurement["predicted_acceleration_bounds"])
            assert lo <= predicted <= hi
            assert abs(Q(measurement["extrapolated_difference"])-predicted) < Q(1, 100000000)


def test_galaxy_forecasts_against_catalogue_and_local_tide():
    data = json.loads((HERE / "gravity-chain.json").read_bytes())
    _, raw = rings.catalogue()
    rows = data["sparc"]["comparisons"]
    names = {row["galaxy"] for row in rows}
    assert len(names) == len(rows) == 37
    for row in rows:
        radii = sorted(raw[row["galaxy"]])
        ro, vo, _, bo = radii[-1]
        ri, vi, _, bi = min(radii[:-1], key=lambda obs: abs(obs[0] - ro/2))
        ratio = sqrt(float(ro*bo/(ri*bi)))
        assert float(vo) == row["outer_speed_km_s"]
        assert row["forecasts"]["oph_inner"]["speed_km_s"] == pytest.approx(sqrt(bo+(vi*vi-bi)*ratio))
        assert row["forecasts"]["isothermal_inner"]["speed_km_s"] == pytest.approx(sqrt(bo+vi*vi-bi))
    local = data["local_observer"]
    tide = local["isotropic_density_contribution"][1]
    assert isclose(tide["inward_difference_m_s2"], tide["gradient_per_s2"]*local["separation_m"])
    assert 3.7e-18 < tide["fraction_of_solar_acceleration_at_au"] < 3.8e-18


def test_disjoint_rotation_curve_with_catalogue_decimals():
    full = json.loads((HERE / "gravity-chain.json").read_bytes())["sparc"]["full_curve_test"]
    check = full["sigma_checks"]["5"]
    assert sum(full["selection_counts"].values()) == full["catalogue_galaxies"] == 175
    assert sum(s["catalogue_rings"] for s in full["galaxies"]) == 3391
    assert check["multiring_galaxies"] == {"compatible": 105, "disjoint_intervals": 10}
    one = Q("12.81")**2 + Q("11.24")**2/2
    two = Q("20.71")**2 + Q("11.38")**2/2
    minimum = ((Q("48.35")-5*Q(".44"))**2-one)**2/(Q("1.45")*one)
    maximum = ((Q("54.55")+5*Q(".71"))**2-two)**2/(Q("2.90")*two)
    witness = check["strongest_disjoint_pair"]
    assert witness["galaxy"] == "UGC05764"
    assert minimum == Q(witness["high_required_minimum_scaled"])
    assert maximum == Q(witness["low_allowed_maximum_scaled"])
    assert minimum > maximum


def test_common_scale_exclusions_and_exact_endpoints():
    full = json.loads((HERE / "gravity-chain.json").read_bytes())["sparc"]["full_curve_test"]
    exclusions = [full["sigma_checks"][k]["pairs_excluding_all_common_scales"] for k in ("1", "3", "5")]
    assert [len(items) for items in exclusions] == [55, 18, 8]
    assert set(exclusions[2]) <= set(exclusions[1]) <= set(exclusions[0])
    assert "UGC05764" in exclusions[2]
    inner = (Q(1), Q(2), Q(0), Q(4))
    # At r=4 and b=1 the two pure terms give outer speeds 1 and 2.
    for speed in (Q(1), Q(3, 2), Q(2)):
        assert shape_witness([inner, (Q(4), speed, Q(0), Q(1))], 5) is None
    for speed, side in ((Q(1, 2), "below_both_profiles"), (Q(3), "above_both_profiles")):
        assert shape_witness([inner, (Q(4), speed, Q(0), Q(1))], 5)["outer_speed"] == side
