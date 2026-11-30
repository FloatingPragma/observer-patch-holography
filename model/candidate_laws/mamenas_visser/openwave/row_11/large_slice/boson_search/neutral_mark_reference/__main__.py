"""Compare signed neutral triplet phases with the retained posted rotations."""

import argparse
import json
from itertools import permutations
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import LINK, RIGHT_LOAD, clean, close, prepare
from ..posted_charge_memory.__main__ import LOAD_LEFT, PORTS, apply, booked_words, local_factors
from ..vertex_or_transient.__main__ import verify
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import LEVELS, dressed_exchange, tag


RECEIPT = Path(__file__).with_name("receipt.json")
ANGLE = pi / 3
SHOTS = 2**20
SEEDS = (346049, 346067)
ARMS = ("posted", "signed_weak_plate", "total_mark_plate", "fixed_offset_plate")
FIXTURES = ((8, False), (8, True), (9, False), (9, True))
RADIUS = sqrt(log(2 * len(SEEDS) * 3 * len(FIXTURES) * len(ARMS) * 2 / .01) / (2 * SHOTS))


def alternating_triplet(frame):
    """Make the normalized volume comparison in the calibrated receiver frame."""
    alternate = np.zeros((3, 3, 3), dtype=complex)
    for i, j, k in permutations(range(3)):
        alternate[i, j, k] = (1 if (j-i) % 3 == 1 else -1) / sqrt(6)
    return turn_three(frame, alternate)


def turn_three(turn, source):
    return np.einsum("ai,bj,ck,ijk->abc", turn, turn, turn, source)


def record_law(source, returned):
    bright = [(source + returned) / 2, (source - 1j * returned) / 2]
    return np.array([np.vdot(wave, wave).real for wave in bright])


def local_offer(readings, marked, reference, turn):
    # Both Ramsey arms transport the other port's spectator identically.
    # The address under test sees its three booked blocks in the comparison arm.
    offset = 3 if marked else 0
    active = turn[offset:offset+3, offset:offset+3]
    close(active.imag, 0)
    close(active.T @ active, np.eye(3))
    close(np.linalg.det(active), 1)

    generator = [(readings[1]-readings[0])/2, sum(readings[:2])/2, .5]
    variants = [phase * active for phase in np.exp(1j * ANGLE * np.array([0, *generator]))]
    laws = np.array([record_law(reference, turn_three(U, reference)) for U in variants])
    expected = np.exp(3j * ANGLE * np.array([0, *generator]))
    # The two measured bright fractions recover the real and imaginary phase.
    close(2*laws[:, 0]-1 + 1j*(2*laws[:, 1]-1), expected)
    close(laws[0], [1, .5])
    # With no bypass phase reference, every terminal comparison on each
    # sharp fixture has the same density for the four variants.
    outgoing = [turn_three(U, reference).ravel() for U in variants]
    density = np.outer(outgoing[0], outgoing[0].conj())
    for wave in outgoing:
        close(np.outer(wave, wave.conj()), density)
    if marked:
        close(laws[2], laws[3])
    return laws


def comparison(laws):
    quadrature = laws[..., 1]
    # Subtract each address's independent empty reference first.
    left, right = np.diff(quadrature.reshape(2, 2, len(ARMS)), axis=1).squeeze(axis=1)
    return (left + right) / 2, (right - left) / 2


def panel(word, codes, frame, rngs):
    factors = local_factors(word)
    # Every service factor has determinant one on both charge sectors.
    for appointment in word:
        for factor in local_factors([appointment]):
            close([np.linalg.det(factor[a:a+3, a:a+3]) for a in (0, 3)], 1)
    reference = alternating_triplet(frame)
    close(np.vdot(reference, reference), 1)
    transported = apply(codes, factors)
    charge_and_flux = np.stack((LOAD_LEFT, RIGHT_LOAD, LINK))
    meters = (charge_and_flux @ abs(transported)**2).T
    close(meters, [[0, 0, 0], [1, 0, 0], [0, 0, 0], [0, 1, 1]])
    for i, observation in enumerate(meters):
        close((charge_and_flux - observation[:, None])**2 @ abs(transported[:, i])**2, 0)
    close(transported.conj().T @ transported, codes.conj().T @ codes)
    laws = np.array([local_offer(meters[i], mark, reference, factors[PORTS.index(port)])
                     for i, (port, mark) in enumerate(FIXTURES)])
    exact = comparison(laws)
    close(exact, [[0, 0, .5, 0], [0, .5, 0, 0]])
    samples = []
    for rng in rngs:
        counts = rng.binomial(SHOTS, np.clip(laws, 0, 1))
        assert np.max(abs(counts/SHOTS-laws)) < RADIUS
        even, odd = comparison(counts/SHOTS)
        close_to_expected = np.max(abs(np.array([even, odd])-exact))
        assert close_to_expected < 2*RADIUS
        assert even[2] - abs(even[3]) > 4*RADIUS
        assert odd[1] - abs(odd[2]) > 4*RADIUS
        samples.append({"bright_counts_by_fixture_arm_and_quadrature": counts.tolist(),
                        "mean_mark_contrast": even, "signed_address_contrast": odd})
    return {"seam": next(f"{byte:02x}" for pair, byte in word if pair == PORTS),
            "word": [(pair, f"{byte:02x}") for pair, byte in word],
            "left_and_right_mark_with_link_calibration": meters,
            "bright_probabilities_by_fixture_arm_and_quadrature": laws,
            "simulated_banks": samples}


def run():
    words, archive = booked_words()
    frame, host, _, booking_record = booking()
    assert (booking_record["source"], booking_record["clear_receiver"]) == PORTS
    charge = charge_readout(frame[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    clear = tag(host, False)
    blank = np.kron(np.kron(clear, clear), LEVELS == 0)
    marked = prepare(tag(frame[:, 0], True), clear, dressed_exchange())
    codes = np.column_stack((blank, marked[:, 0], blank, marked[:, 1]))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = [{"sweep": sweep, **panel(word, codes, frame, rngs)} for sweep, word in words]
    return clean({"archive": archive, "booking": booking_record, "charge_reference": charge,
                  "fixtures": FIXTURES, "arm_order": ARMS, "phase_plate_angle": ANGLE,
                  "shots_per_setting": SHOTS, "bank_seeds": SEEDS,
                  "simultaneous_99_probability_radius": RADIUS, "panels": panels})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified signed triplet phases with booked marked and empty references.")
