import math

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release import channel
from model.candidate_laws.mamenas_visser.openwave.row_04.two_readings import measure


def test_native_census_and_separating_controls():
    report = measure.run()
    settings = {(tuple(s["edge"]), s["active"]) for s in report["ordered_native_settings"]}
    assert settings == {(e, active) for e in channel.EDGES for active in (False, True)}
    for row in report["ordered_native_settings"]:
        assert row["both_labels_return_given_launch_lexicographic"] == [1.0] * 9
        assert row["both_flat_click"] == 1
    pairs = {"address_swap": (1/3, 1), "quarter_exchange": (5/6, 1),
             "coherent_half_exchange": (2/3, 1), "one_joint_label_phase": (1, 49/81),
             "left_sector_transfer": (0, 0), "sector_erasure": (1/9, 1/9)}
    for name, expected in pairs.items():
        row = report["controls"][name]
        np.testing.assert_allclose([row["uniform_pair_return"], row["both_flat_click"]],
                                   expected, atol=1e-12, rtol=0)


def test_two_copy_forecast_and_perfect_endpoint():
    forecast = measure.counting_forecast(120)
    assert measure.contact_bound(0, 0) == 0
    assert measure.contact_bound(0, 1) == measure.contact_bound(1, 0) == 1
    assert forecast["ideal_launch_host_upper"] < 5/6 < forecast["ideal_launch_home_lower"]
    assert forecast["two_copy_drift_through_150"] == 300 * forecast["one_contact_half_diamond_upper"]
    assert sum([.01 / 240] * 240) == pytest.approx(.01)
    assert -math.expm1(math.log(.01/240) / 2**33) == forecast["upper_miss_in_each_bank"]
    archived = measure.archived_launch_forecast(120)
    threshold = 5/6
    assert archived["contact_banks"] == 480
    assert sum(archived["familywise_risk"].values()) == pytest.approx(.01)
    assert archived["at_two_to_33"]["worst_host_upper"] >= threshold
    assert archived["smallest_equal_size_for_this_bound"]["trials_per_bank"] == 10_581_617_748
    assert archived["one_trial_below"]["worst_host_upper"] >= threshold
    power = archived["first_sufficient_power_of_two"]
    assert power["trials_per_bank"] == 2**34
    assert power["worst_host_upper"] < threshold < power["worst_home_lower"]
    with pytest.raises(ValueError):
        measure.contact_bound(-.01, 0)


def test_bounded_isometries_with_environment_leakage_and_a_spectator():
    # The norm on a single side of the dilation bounds the trace distance for
    # every entangled spectator. Compare it with the proof for nonzero noise.
    rng = np.random.default_rng(4402701)
    d = channel.D
    outside, env = 12, 3
    embed = np.eye(outside)[:, :d]
    eta0 = np.array([1, 0, 0])
    ideal = np.kron(embed, eta0[:, None])
    for strength in (1e-5, .001, .03, .12):
        noise = rng.normal(size=ideal.shape) + 1j*rng.normal(size=ideal.shape)
        u, _, vh = np.linalg.svd(ideal + strength*noise, full_matrices=False)
        actual = u @ vh
        kraus = actual.reshape(outside, env, d).transpose(1, 0, 2)
        labels, flat = measure.readings(kraus, embed)
        evolved = (actual @ measure.FLAT).reshape(outside, env)
        eta = (embed @ measure.FLAT).conj() @ evolved
        eta /= np.linalg.norm(eta)
        at_source = np.linalg.norm(actual - np.kron(embed, eta[:, None]), ord=2)
        upper = measure.contact_bound(1 - labels.mean(), 1 - flat)
        assert min(1.0, at_source) <= upper + 1e-11

        # Directly compare a concrete reference-entangled output and its target.
        reference = np.eye(d).reshape(-1) / np.sqrt(d)
        target = np.kron(embed, np.eye(d)) @ reference
        outputs = [np.kron(k, np.eye(d)) @ reference for k in kraus]
        observed = sum(np.outer(v, v.conj()) for v in outputs)
        difference = observed - np.outer(target, target.conj())
        assert .5 * sum(abs(np.linalg.eigvalsh(difference))) <= upper + 1e-11
