"""Compare independently read partner tags with the rate of signed exchange."""

import argparse
import json
from pathlib import Path

import numpy as np

from .neutral_phase_current import TOL, booked_arms, move_axis


OUT = Path(__file__).with_name("neutral-partner-selectivity.json")


def make_tags(frame, marked_turn):
    a, b, _ = frame.T
    neutral = np.stack((a + 1j*b, a - 1j*b), axis=1) / np.sqrt(2)
    values, vectors = np.linalg.eig(marked_turn[3:, 3:])
    charged = vectors[:, [np.argmax(values.imag), np.argmin(values.imag)]]
    assert values.imag.max() > TOL and values.imag.min() < -TOL
    for tags in (neutral, charged):
        np.testing.assert_allclose(tags.conj().T @ tags, np.eye(2), atol=TOL, rtol=0)
    return neutral, charged, np.angle(values[[np.argmax(values.imag), np.argmin(values.imag)]])


def panel(host, neutral_tags, charged_tags, first_turn, second_turn):
    # The outer registers are the donor, the clear host and the marked partner.
    first = np.eye(6, dtype=complex)
    first[:3, :3] = first_turn
    prepared_host = first_turn @ host
    neutral_at_partner = second_turn[:3, :3] @ first_turn @ neutral_tags
    partner_at_receiver = second_turn[3:, 3:] @ charged_tags
    probabilities = np.zeros((2, 2, 2, 2))
    exchange = np.zeros((2, 2))
    selected = np.zeros((2, 2))
    signed_joint = np.zeros((2, 2, 2, 2))
    # Install the changed interaction only for the positive control. It
    # admits equal projected tags at the incoming mixed-sector contact.
    mate = [(first_turn @ a, b) for a, b in zip(neutral_tags.T, charged_tags.T)]
    for i, donor in enumerate(neutral_tags.T):
        for j, charged in enumerate(charged_tags.T):
            offered = np.zeros((6, 6, 6), dtype=complex)
            offered[:3, :3, 3:] = np.einsum("a,b,c->abc", donor, host, charged)
            # The original service posts separate local turns. With these
            # orthogonal-sector stocks no native turn enters the exchange mask.
            native = move_axis(move_axis(offered, first, 0), first, 1)
            native = move_axis(move_axis(native, second_turn, 1), second_turn, 2)
            assert np.count_nonzero(native[:, 3:, :3]) == 0
            for s, first_sign in enumerate((1, -1)):
                branch = (offered + first_sign * offered.swapaxes(0, 1)) / 2
                branch = move_axis(move_axis(branch, first, 0), first, 1)
                admitted = np.zeros_like(branch)
                for neutral_axis, charged_axis in mate:
                    weights = np.einsum("abc,b,c->a", branch[:, :3, 3:],
                                        neutral_axis.conj(), charged_axis.conj())
                    admitted[:, :3, 3:] += np.einsum("a,b,c->abc", weights, neutral_axis, charged_axis)
                for t, second_sign in enumerate((1, -1)):
                    after = (branch + second_sign * branch.swapaxes(1, 2)) / 2
                    after = move_axis(move_axis(after, second_turn, 1), second_turn, 2)
                    exchange_branch = after[:3, 3:, :3]
                    # Reading the transported host at the donor heralds arrival
                    # independently of the two analysers' reported tags.
                    cooled = np.einsum("a,abc->bc", prepared_host.conj(), exchange_branch)
                    rate = float(np.linalg.norm(cooled)**2)
                    exchange[i, j] += rate
                    signed_joint[i, j, s, t] = rate
                    tagged = partner_at_receiver.conj().T @ cooled @ neutral_at_partner.conj()
                    probabilities[i, j] += (abs(tagged)**2).T

                    admitted_exchange = second_sign * admitted.swapaxes(1, 2)[:, 3:, :3] / 2
                    selected[i, j] += float(np.linalg.norm(
                        np.einsum("a,abc->bc", prepared_host.conj(), admitted_exchange[:3])
                    )**2)
    return exchange, probabilities, signed_joint, selected


def run():
    _, frame, first_turns, second_turns, booking = booked_arms()
    observed_count = booking["original_second_booking_byte"].bit_count()
    neutral, charged, phases = make_tags(frame, second_turns[observed_count])
    expected = (np.eye(4).reshape(2, 2, 2, 2)) / 4
    for first in first_turns:
        for second in second_turns:
            rate, tags, signed, selected_rate = panel(frame[:, 2], neutral, charged, first, second)
            np.testing.assert_allclose(rate, .25, atol=TOL, rtol=0)
            np.testing.assert_allclose(tags, expected, atol=TOL, rtol=0)
            np.testing.assert_allclose(signed, .0625, atol=TOL, rtol=0)
            np.testing.assert_allclose(selected_rate, .25*np.eye(2), atol=TOL, rtol=0)
    independent = np.linalg.svd(rate, compute_uv=False)
    selected = np.linalg.svd(selected_rate, compute_uv=False)
    np.testing.assert_allclose(independent, [.5, 0.], atol=TOL, rtol=0)
    np.testing.assert_allclose(selected, [.25, .25], atol=TOL, rtol=0)
    return {
        "booking": booking,
        "independent_charged_reference_eigenphases_rad": np.round(phases, 12).tolist(),
        "count_pairs_checked": len(first_turns)*len(second_turns),
        "ordinary_current_probability_by_neutral_and_partner_tag": [[0., 0.], [0., 0.]],
        "ordinary_mixed_contact_negative_probability": .5,
        "retained_acceptance_per_start_by_neutral_and_partner_tag": np.round(rate, 12).tolist(),
        "each_retained_sign_word_per_start": np.round(signed, 12).tolist(),
        "joint_detector_probabilities_by_input_and_readout_tag": np.round(tags, 12).tolist(),
        "retained_acceptance_singular_values": np.round(independent, 12).tolist(),
        "matched_input_filter_control_acceptance": np.round(selected_rate, 12).tolist(),
        "matched_input_filter_refusal_or_no_arrival": np.round(1-selected_rate, 12).tolist(),
        "matched_input_filter_singular_values": np.round(selected, 12).tolist(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    observed = run()
    if args.write:
        OUT.write_text(json.dumps(observed, indent=2, allow_nan=False) + "\n")
    elif observed != json.loads(OUT.read_text()):
        raise SystemExit("Neutral partner selectivity does not reproduce the receipt")
    print("Verified both orbital tags, all 81 posted setting pairs and the independent partner-selectivity control.")
