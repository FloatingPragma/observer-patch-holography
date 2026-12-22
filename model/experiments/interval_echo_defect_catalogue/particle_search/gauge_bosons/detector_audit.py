"""Compare the charged-circuit polarization instruments with measure-and-prepare channels."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from . import measure
import numpy as np
from scipy.stats import beta


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "detector_audit.json"
SEED = 903841
SHOTS = 2**49
BASES = list(measure.BASES.items())
IDENTITY = np.eye(2)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
SOURCE_FAILURES = [(s, n) for s in range(4) for n in range(4) if (s, n) != (0, 1)]
FIRST_REMOTE = len(SOURCE_FAILURES)


def output(operators, rho):
    return np.einsum("rif,ij,tjf->rt", operators, rho, operators.conj())


def effect(operators):
    return np.einsum("rif,rjf->ij", operators.conj(), operators)


def local_replacement(box, wait):
    """Build a POVM and physical replacement state for every recorded outcome."""
    amplitudes = measure.joint_amplitudes(box, wait)[0]
    total_effect = np.zeros((2, 2), complex)
    smallest_eigenvalue = 1.
    max_error = 0.
    received, eligible = 0., 0.
    for s, source_result in enumerate(amplitudes):
        # The two complementary port flags may be produced by single input effects.
        for port in (0, 2):
            single = source_result[[port]]
            flag_effect = effect(single)
            assert np.linalg.eigvalsh(flag_effect).min() >= -1e-15
            total_effect += flag_effect
            for probe in (IDENTITY, *PAULI):
                error = abs((flag_effect @ probe).trace() - output(single, probe)[0, 0])
                max_error = max(max_error, error)

        pair = source_result[[1, 3]]
        values, vectors = np.linalg.eigh(effect(pair))
        assert values.min() > 0
        root = (vectors * np.sqrt(values)) @ vectors.conj().T
        inverse = (vectors / np.sqrt(values)) @ vectors.conj().T
        normalized = np.einsum("rif,ij->rjf", pair, inverse)
        center = output(normalized, IDENTITY / 2)
        effects, replacements = [], []
        for axis in PAULI:
            response = output(normalized, axis / 2)
            for sign in (1, -1):
                projector = (IDENTITY + sign * axis) / 2
                effects.append(root @ projector @ root / 3)
                state = center + sign * 3 * response
                np.testing.assert_allclose(state.trace(), 1, atol=2e-13, rtol=0)
                smallest_eigenvalue = min(smallest_eigenvalue, np.linalg.eigvalsh(state)[0])
                replacements.append(state)
        total_effect += sum(effects)
        for probe in (IDENTITY, *PAULI):
            replacement = sum(np.trace(e @ probe) * r for e, r in zip(effects, replacements, strict=True))
            max_error = max(max_error, np.linalg.norm(output(pair, probe) - replacement, 2))
        if s == 0:
            for _, basis in BASES:
                for phi in basis:
                    rho = np.outer(phi, phi.conj())
                    out = output(pair, rho)
                    eligible += out.trace().real / 6
                    received += (rho @ out).trace().real / 6
    np.testing.assert_allclose(total_effect, IDENTITY, atol=2e-13, rtol=0)
    assert smallest_eigenvalue > 0.49 and max_error < 2e-13
    return {
        "classical_outcomes": 4 * (2 + 6),
        "minimum_replacement_state_eigenvalue": round(float(smallest_eigenvalue), 10),
        "max_absolute_error_upper_check_on_identity_and_three_pauli_inputs": 2e-13,
        "eligible_per_original_launch_source_zero_receiver_1_or_3": float(f"{eligible:.12g}"),
        "six_state_matching_fidelity_given_eligible": round(float(received / eligible), 12),
    }


def number_probabilities(instruments, arm):
    """Six source preparations and three independently selectable receiver analyzers."""
    levels, fields, transfer = instruments
    all_settings = []
    for _, basis in BASES:
        for phi in basis:
            at_source = np.einsum("m,smf->sf", phi, fields)
            source = np.stack([np.sum(abs(at_source[:, levels == n])**2, axis=1) for n in range(4)], axis=1)
            if arm == "source_off":
                # Fourier read of the undriven path. Only vacuum with source 1 or 3 occurs.
                source[:] = 0
                source[[1, 3], 0] = abs(phi)**2
            settings = []
            for _, analyzer in BASES:
                rotate = np.eye(4, dtype=complex)
                rotate[np.ix_([1, 3], [1, 3])] = analyzer.conj()
                remote = abs(rotate @ transfer @ phi)**2
                if arm == "random_quarter_turn":
                    turned = abs(rotate @ transfer @ PAULI[2] @ phi)**2
                    remote = (remote + turned) / 2
                if arm == "source_off":
                    remote[:] = 0
                failure = source[0, 1] - remote.sum()
                setting = np.array([*[source[i] for i in SOURCE_FAILURES], *remote, failure])
                assert np.all(setting >= 0)
                np.testing.assert_allclose(setting.sum(), 1, rtol=0, atol=2e-13)
                settings.append(setting)
            all_settings.append(settings)
    return np.array(all_settings)


def interval(count, trials):
    # One simultaneous 99% family for three probabilities in each of the four arms.
    tail = .01 / (2 * 3 * 4)
    lo = beta.ppf(tail, count, trials - count + 1) if count else 0.
    hi = beta.isf(tail, count + 1, trials - count) if count < trials else 1.
    return [float(lo), float(hi)]


def score(counts):
    selected, correct = 0, 0
    remote = counts[:, :, FIRST_REMOTE:]
    for i in range(6):
        matching_axis = remote[i, i // 2]
        selected += int(matching_axis[1] + matching_axis[3])
        correct += int(matching_axis[(1, 3)[i % 2]])
    accepted = int(remote[:, :, [1, 3]].sum())
    results = {
        "all_analyzers_accepted": accepted,
        "acceptance_per_original_interval": interval(accepted, SHOTS),
        "matched_analyzer_accepted": selected, "matched_correct": correct,
        "matched_acceptance_per_original_interval": interval(selected, SHOTS),
    }
    if selected:
        fidelity = interval(correct, selected)
        weight = results["matched_acceptance_per_original_interval"]
        corners = np.outer(weight, np.asarray(fidelity) - 2/3)
        results.update(
            conditional_fidelity=correct / selected, conditional_fidelity_interval=fidelity,
            excess_over_measure_prepare_per_original=(correct - (2/3) * selected) / SHOTS,
            excess_interval_per_original=[float(corners.min()), float(corners.max())],
        )
    return results


def run():
    box = measure.maxwell.Box(4)
    local = {str(t): local_replacement(box, t) for t in (0, 4)}
    rng = np.random.default_rng(SEED)
    flight = measure.number_instruments(box, 4)
    idle = measure.number_instruments(box, 0)
    arms = {}
    for arm in ("free", "random_quarter_turn", "zero_wait", "source_off"):
        p = number_probabilities(idle if arm == "zero_wait" else flight, arm)
        draws = rng.multinomial(SHOTS, p.ravel() / p.sum()).reshape(p.shape)
        assert draws.sum() == SHOTS
        arms[arm] = {"counts": draws.tolist(), **score(draws)}
    assert arms["free"]["excess_interval_per_original"][0] > 0
    assert arms["free"]["acceptance_per_original_interval"][0] > arms["zero_wait"]["acceptance_per_original_interval"][1]
    assert arms["source_off"]["all_analyzers_accepted"] == 0
    return {
        "apparatus": "side-four Wilson–Maxwell box, wait four, occupation cap three",
        "local_field_unread_replacement": local,
        "number_selected": {
            "shots_per_arm_including_unmatched_settings": SHOTS, "seed": SEED,
            "inputs": ["R", "L", "+X", "-X", "+Y", "-Y"],
            "independent_analyzers": ["circular", "X", "Y"],
            "outcomes": [*[f"source path {s}, number {n}" for s, n in SOURCE_FAILURES],
                         *[f"source (0,1), receiver vacuum, port {r}" for r in range(4)],
                         "source (0,1), receiver field nonvacuum"],
            "measure_prepare_fidelity_ceiling": "2/3 for a uniform six-state input, including input-dependent loss",
            "simultaneous_coverage_at_least": 0.99, "arms": arms,
        },
        "analysis_source_sha256": sha256(Path(measure.__file__).read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(RECEIPT.read_text()) == result
        print("Verified all local replacement effects and the global number-selected six-state records.")
