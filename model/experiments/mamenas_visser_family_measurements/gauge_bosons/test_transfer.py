"""Cross-check the transfer calculation and recover the results directly from the terminal counts."""
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour
from model.experiments.mamenas_visser_family_measurements.gauge_bosons import __main__ as experiment


def test_two_hop_calculation_against_full_seam_instrument():
    # Both links use noncommuting native turns. Trace out the previous port before the next hop.
    first, second, target = experiment.RAILS[0]
    source = colour.density(np.array([1, 1j, -2])/np.sqrt(6))
    blank = law.SECTORS[0]/3
    steps = []
    for edge, contrast in (((first, second), .63), ((second, target), 1.14)):
        gates = law.seam_kraus(edge, contrast)
        steps.append((edge, gates[0][:3, :3], True))
    for exchange in (0., .5, 1.):
        at_port = np.pad(source, ((0,3),(0,3)))
        for (edge, _, _), contrast in zip(steps, (.63, 1.14), strict=True):
            joint = law.exchange_control(law.seam_kraus(edge, contrast), np.kron(at_port, blank), exchange)
            at_port = law.marginals(joint)[1]
        decoded = experiment.receiver(source, [target], experiment.paths(steps, exchange), [np.eye(3)]*12)
        np.testing.assert_allclose(decoded, at_port[:3,:3], atol=1e-12, rtol=0)


def test_pair_transfer_preserves_phase_only_when_both_rails_arrive():
    pair = experiment.tags()["g8"]
    steps = [(rail[t-1:t+1], law.seam_kraus(rail[t-1:t+1], .7)[0][:3,:3], True)
             for t in (1,2) for rail in experiment.RAILS]
    dest = [r[-1] for r in experiment.RAILS]
    frames = experiment.paths(steps, 1.)[0][2]
    for exchange in (0., .5, 1.):
        branches = experiment.paths(steps, exchange)
        diff = np.subtract(*[experiment.receiver(r, dest, branches, frames) for r in pair])
        np.testing.assert_allclose(diff, exchange**4*(pair[0]-pair[1]), atol=1e-12, rtol=0)


def test_raw_counts_decode_and_resolve_controls_and_effort():
    receipt = json.loads(experiment.RECEIPT.read_text())
    weights = colour.pair_weights()
    for lab in receipt["labs"]:
        assert sum(lab["accepted_clock_prefix"]) == 2
        assert len(lab["releases"]) == 22
        for row in lab["releases"]:
            name, effort = row["tag"], row["effort"]
            is_pair = name in weights
            expected_cost = .5 if is_pair else 1.
            low, high = effort["host_subtracted_simultaneous_interval"]
            assert low <= expected_cost <= high

            def sum_per_tick(key):
                rows = row[key]
                assert len(rows) == 16
                return sum(aa+bb-2*ab for a,b,aa,bb,ab in rows) / receipt["shots_per_swap_bank"]

            raw = sum_per_tick("bookings_a_b_aa_bb_ab") - sum_per_tick("blank_bookings_a_b_aa_bb_ab")
            assert raw == effort["host_subtracted_mismatch_per_tick"]

            for position, result in row["appointments"].items():
                estimates = []
                for counts in result["on_off_counts"]:
                    n = receipt["shots_per_terminal_setting"]
                    counts = np.array(counts)
                    assert np.all(counts.sum(axis=-1) == n)
                    estimate = (counts*weights[name]).sum()/n if is_pair else counts[0]/n
                    estimates.append(estimate)
                assert abs(estimates[0]-estimates[1]-result["difference"]) < 1e-9
                low, high = result["simultaneous_interval"]
                assert low <= result["exact_difference"] <= high
                if position.startswith("native"):
                    assert result["exact_difference"] == 0
                else:
                    assert low > 0
