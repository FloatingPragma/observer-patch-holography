import json

import numpy as np
import pytest

from .__main__ import RECEIPT, lookup, run


@pytest.fixture(scope="module")
def experiment():
    return run()


def test_complete_inventory_separates_native_evidence_from_target_and_comparator(experiment):
    assert experiment == json.loads(RECEIPT.read_text())
    assert len({r["id"] for r in experiment["species"] if r["status"] == "open"}) == 17
    assert len(experiment["conjugate_and_signed_channels"]) == 14
    for row in experiment["species"]:
        assert lookup(experiment, row["particle"]) == row
        assert row["mamenas_visser"] and row["interval_echo_apparatus"] and row["field_or_detector_needed"]
    for item in experiment["conjugate_and_signed_channels"]:
        assert lookup(experiment, item["aliases"][0])["selected_channel"] == item["name"]
    assert lookup(experiment, "charm antiquark")["channel_SM_charge_in_e"] == "−2/3"
    assert lookup(experiment, "w-")["channel_SM_charge_in_e"] == "−1"
    assert lookup(experiment, "muon antineutrino")["id"] == "nu-mu"
    active = [k for k in experiment["gluon_directions"] if lookup(experiment, k)["in_native_first_triplet_generator_span"]]
    assert active == ["g2", "g5", "g7"]
    with pytest.raises(ValueError):
        lookup(experiment, "unregistered")


def test_colour_and_nondegenerate_spectrum_distinguish_direct_dictionary(experiment):
    colour = experiment["colour"]
    assert colour["generator_rank_in_first_triplet"] == 3
    native = colour["singlet_return"]["native"]
    control = colour["singlet_return"]["common_colour_phase_control"]
    assert all(x["no"] == 0 for x in native.values())
    assert control["representation_and_conjugate"]["no"] == control["alternating_triple"]["no"] == 0
    assert control["same_representation_pair"]["born_probability"] == pytest.approx(1 / 9)
    spec = experiment["spectroscopy"]
    low, high = spec["gap_ratio_interval_99pct"]
    assert low < 2 < high < 2.1
    assert spec["ordered_seam_and_contrast_checks"] == 240
    assert spec["positive_gap_triples_both_sectors"] == 16
    pdg_lo, pdg_hi = spec["charged_lepton_reported_mass_error_box"]
    assert spec["range_across_both_sector_triplets"][1] < 3.62 < pdg_lo < spec["charged_lepton_PDG_ratio"] < pdg_hi
    p = np.array(spec["local_three_tag_probabilities_after_one_tick"])
    np.testing.assert_allclose(p.sum(0), [1] * 3, atol=1e-11)
    assert np.max(abs(np.array(spec["local_three_tag_counts_by_source"]).T / experiment["shots_per_particle_bank"] - p)) < .004


def test_complete_feedback_records_and_contrast_twins(experiment):
    data = experiment["circular_transfer"]
    assert len(data["public_bookings"]) == len({tuple(r["seam"]) for r in data["public_bookings"]}) == 60
    plus, minus = data["opposite_circular_launches"]
    assert plus["source_plus"]["no"] == minus["source_plus"]["yes"] == 0
    assert plus["remote_plus"]["born_probability"] == minus["remote_plus"]["born_probability"] == .5
    records = experiment["scalar_and_feedback"]
    first, second = records["equal_scalar_sources"]
    assert first["phi"] == second["phi"] == pytest.approx(2 / 3)
    assert first["second_sector"]["no"] == second["second_sector"]["yes"] == 0
    for entry in (first, second):
        lo, hi = entry["swap"]["phi_interval"]
        assert lo < entry["phi"] < hi
    real_sources = records["changed_real_source_with_rebooked_contrast"]
    assert [r["phi"] for r in real_sources] == [0, 2]
    assert real_sources[0]["receiver_return"]["born_probability"] - real_sources[1]["receiver_return"]["born_probability"] > .55


def test_fractional_face_means_and_both_weak_sign_controls(experiment):
    data = experiment["sector_charge"]
    assert data["one_port_mean_above_empty"] == pytest.approx(2 / 3)
    assert data["one_port_mean_above_full"] == pytest.approx(-1 / 3)
    counts = data["whole_face_counts"]
    assert {w for w, n in counts.items() if n} == {"011", "101", "110"}
    assert sum(counts.values()) == experiment["shots_per_particle_bank"]
    assert data["coherent_return_before_service"]["no"] == 0
    assert data["coherent_return_after_service"]["born_probability"] == pytest.approx(1 / 3)
    for row in data["opposite_sector_exchange_at_contrast_squared_two_thirds"]:
        assert row["native"]["yes"] == 0
        assert row["quarter_swap"]["born_probability"] == .25
