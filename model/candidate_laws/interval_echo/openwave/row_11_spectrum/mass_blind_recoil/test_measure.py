import json

import numpy as np

from ..mobile_bound import measure as bound
from ..mobile_bound import sector as native
from ..mobile_bound.test_bound import direct_word_hamiltonian
from . import measure


def test_held_detectors_in_full_word_space():
    """Check both projector signs and the weak flag on the uncompressed ring."""
    saved = json.loads((measure.HERE / "results.json").read_text())
    n = native.prepare(1)["route"]
    assert len(n) == bound.N
    n = len(n)
    for case in saved["cases"]:
        d, k = case["alternating_defects"], case["kappa"]
        words, full = direct_word_hamiltonian(n, d, k)
        _, addresses = native.orbits(n, d)
        reps, shifts = np.array([addresses[w] for w in words]).T
        loads = np.array(words)
        offset0, v0, _, center = native.eigenpair(n, d, k, 0)
        before = v0[reps] / np.sqrt(n)
        p_rest = case["rest"]["outcome_probabilities"][-1]
        np.testing.assert_allclose(full @ before, (center + offset0) * before, atol=1e-13)
        for row in case["held"]:
            index = row["index"]
            offset, vm, _, _ = native.eigenpair(n, d, k, index)
            theta = 2 * np.pi * index / n
            after = vm[reps] * np.exp(1j * theta * shifts) / np.sqrt(n)
            np.testing.assert_allclose(full @ after, (center + offset) * after, atol=1e-13)
            assert abs(np.vdot(after, before)) < 1e-13
            f = bound.filter_amplitude(offset, center, d)
            ramp = np.exp(-1j * theta * ((loads - 1) @ np.arange(n)))
            flag = loads[:, 0] == 0
            for name, intervention in (("phase_ramp", ramp), ("vacancy_flag", flag)):
                reading = row[name]
                p = p_rest * abs(f * np.vdot(after, intervention * before)) ** 2
                np.testing.assert_allclose(reading["outcome_probabilities"][-1], p, atol=1e-14)
                assert sum(reading["acceptance_counts"]) == measure.SHOTS
                for pairs in reading["clock"]["counts_by_time"]:
                    assert all(sum(pair) == measure.SHOTS for pair in pairs)
                if "recoil_interval" in reading:
                    lo, hi = reading["recoil_interval"]
                    assert lo <= offset - offset0 <= hi
            assert row["no_intervention"]["acceptance_counts"][-1] == 0


def test_clock_and_detector_distinguish_blind_spot():
    saved = json.loads((measure.HERE / "results.json").read_text())
    for case in saved["cases"]:
        for row in case["held"]:
            weak = case["alternating_defects"] == 5 and row["index"] == 5
            assert row["both_clocks_resolved"] == (not weak)
            if weak:
                assert row["vacancy_flag"]["outcome_probabilities"][-1] < 1e-7
                assert row["phase_ramp"]["outcome_probabilities"][-1] > 0.05
            else:
                assert row["clocks_compatible"]
    assert not any(row["compatible"] for row in saved["shared_shell_checks"])
