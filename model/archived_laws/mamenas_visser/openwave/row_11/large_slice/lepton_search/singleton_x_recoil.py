"""Test the one-mark recoil aperture and energy reference on the native X gateway."""

import json
from pathlib import Path

import numpy as np

from ..same_arrival_recoil.impulse import phase_probabilities
from . import spectator_work_meter as work


RESULT = Path(__file__).with_name("singleton-x-recoil.json")


def stock_vector(orbital, marked):
    result = np.zeros(6, complex)
    start = 3 * int(marked)
    result[start:start + 3] = orbital
    return result


def run():
    lab = work.lab
    owners, words, stocks, digest = work.enrolled()
    basis, gap = work.rung_basis()
    source, peer = lab.PORTS
    clear = min(p for p in range(12) if (int(words[1]) >> p) & 1 == 0
                and tuple(sorted((p, peer))) in lab.law.LABELLING)
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    trials = []
    max_retained = 0.0
    # The two ledgers use the same rung spacing and apparatus. The second
    # adds one measured rung per marked stock everywhere, including the stores'
    # material inputs. A change of inventory against the empty reference can
    # distinguish these definitions; a move within an inventory cannot.
    ledgers = np.array([[0, gap, 2 * gap], [gap, 2 * gap, 3 * gap]])
    for t in range(2):
        banks = np.frombuffer(bytes.fromhex(capture[f"sign{t + 1}"]), "u1").reshape(2, 33)
        if t:
            stocks, checked = lab.second_internal(stocks, words, owners)
            np.testing.assert_array_equal(checked, banks[:, :30])
        assert banks[0, 31] == banks[1, 31]
        n = int(banks[0, 31]).bit_count()
        before = abs(basis.conj().T @ stocks[0, source])**2
        stocks = lab.turn_gateway(stocks, n)
        after = abs(basis.conj().T @ stocks[0, source])**2
        expected_before, expected_after = ledgers @ before, ledgers @ after
        np.testing.assert_allclose(expected_after - expected_before, 0, atol=2e-13)
        np.testing.assert_allclose(expected_after, [gap, 2 * gap], atol=2e-13)
        vectors = [stock_vector(stocks[0, source], True), stock_vector(stocks[1, peer], True),
                   stock_vector(stocks[1, clear], False)]
        wave = np.einsum("i,j,k->ijk", *vectors)
        plus_minus = phase_probabilities(wave)[1:]
        np.testing.assert_array_equal(plus_minus, [0, 0])
        # Extension to two retained comparisons: test both causal SWAP signs
        # at A/B and B/C. Their subnormalized branches preserve two marks.
        total = 0.0
        for ab in [-1, 1]:
            first = (wave + ab * wave.swapaxes(0, 1)) / 2
            for bc in [-1, 1]:
                second = (first + bc * first.swapaxes(1, 2)) / 2
                total += float(np.vdot(second, second).real)
                max_retained = max(max_retained, float(phase_probabilities(second)[1:].max()))
        np.testing.assert_allclose(total, 1, atol=2e-13)
        recorded = np.frombuffer(bytes.fromhex(capture[f"click{t + 1}"]), "<u2").reshape(2, 2)
        trials.append({
            "sweep": t + 1, "shared_negative_count": n,
            "original_source_reader_bits": ((recorded[0] >> source) & 1).tolist(),
            "original_peer_reader_bits": ((recorded[1] >> peer) & 1).tolist(),
            "two_calibrated_oriented_recoil_probabilities": plus_minus.tolist(),
            "one_turn_rung_probabilities_on_original_X_before_after": [before.tolist(), after.tolist()],
            "two_candidate_marked_energy_means_relative_to_empty": expected_after.tolist(),
            "two_candidate_mean_increments_across_the_posted_turn": (expected_after - expected_before).tolist(),
        })
    controls = []
    e = np.eye(6)
    b = np.einsum("i,j,k->ijk", e[0], e[3], e[0])
    for sign in [1, -1]:
        standard = (b + 1j * sign * b.swapaxes(1, 2)) / np.sqrt(2)
        controls.append(phase_probabilities(standard)[1:].tolist())
    np.testing.assert_allclose(controls, [[1, 0], [0, 1]], atol=2e-15)
    assert max_retained == 0
    return {
        "archive_capture_sha256": digest, "rows_ports_A_B_C": [[lab.ROWS[0], source],
        [lab.ROWS[1], peer], [lab.ROWS[1], clear]], "material_marks_A_B_C": [1, 1, 0],
        "one_turn_phase_gap_rad": float(gap), "native_X": trials,
        "largest_recoil_probability_for_either_sign_after_retaining_both_SWAPS": max_retained,
        "one_mark_reference_probabilities_plus_minus": controls,
        "energy_ledgers_shift_per_mark": float(gap),
        "scope": "Original 10M X source. The increment is for the calibrated internal rung dial. The two rival empty-reference energies illustrate nonidentifiability at fixed total mark count, in radians per reference turn, without an SI calibration.",
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(out)
    else:
        print(out, end="")
