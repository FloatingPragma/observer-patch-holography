"""Book one oriented internal contact on cold, physically reversed port preparations."""

import argparse
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..observer_time.__main__ import EDGE, SETTING, registered_generator
from ..particle_hole.__main__ import branches, references


ATOL = 2e-12


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=ATOL, rtol=0)


def source_frame():
    """Commission both triplets on the same registered source clock."""
    modes, gaps, energy = references()
    basis = np.column_stack(modes)
    levels = np.concatenate(gaps)
    close(basis.conj().T @ basis, np.eye(6))
    close(basis.conj().T @ energy @ basis, np.diag(levels))
    for mode, gap in zip(modes, gaps, strict=True):
        readings = mode.conj().T @ registered_generator() @ mode
        close(readings - readings[0, 0] * np.eye(3), np.diag(gap))
        if gap[0] != 0 or np.min(np.diff(gap)) <= 0:
            raise ArithmeticError("Cold ray and two resolved excited rungs required")
    return basis, levels


def read_banks(instrument, inputs, meter):
    """Columns are distinct enrollments. Banks retain sign and both port levels."""
    by_sign = []
    for sign, branch in zip((1, -1), instrument, strict=True):
        weights = np.zeros(inputs.shape)
        for operator in branch:
            returned = operator @ inputs
            # The sharp comparison identifies the two reversed inputs up to its
            # scalar sign, including for every subsequent joint measurement.
            close(returned[:, 1], sign * returned[:, 0])
            weights += abs(meter.conj().T @ returned) ** 2
        by_sign.append(weights.T.reshape(2, 6, 6))
    return np.stack(by_sign, axis=1)


def turn_prediction(edge, basis):
    """Factorized detector law after either service on the two unlike sectors."""
    banks = np.zeros((2, 6, 6))
    for sign, contrast in enumerate((0., SETTING)):
        turn = sum(law.seam_kraus(edge, contrast))
        outgoing = abs(basis.conj().T @ turn @ basis[:, [0, 3]]) ** 2
        ordered = np.outer(outgoing[:, 0], outgoing[:, 1])
        banks[sign] = (ordered + ordered.T) / 4
    return banks


def run():
    basis, levels = source_frame()
    energy = levels[:, None] + levels[None, :]
    excited = energy > 0
    meter = np.kron(basis, basis)
    # One fixed ordered host word (clear, marked). Prepare the same two stocks
    # at opposite addresses in the second cohort. No address read drives service.
    inputs = meter[:, [3, 18]]
    idle = (abs(meter.conj().T @ inputs) ** 2).T.reshape(2, 6, 6)
    close(idle[0, 0, 3], 1)
    close(idle[1, 3, 0], 1)
    close(idle[:, excited].sum(axis=1), 0)
    turn_off = np.zeros((2, 6, 6))
    turn_off[:, 0, 3] = turn_off[:, 3, 0] = .25

    edges = sorted({edge for a, b in law.LABELLING for edge in ((a, b), (b, a))})
    if len(law.LABELLING) != 30 or len(edges) != 60:
        raise ArithmeticError("The complete internal menu is 30 seams in two orders")
    antipodes = []
    for vectors in law.port_vectors():
        pairs = [np.flatnonzero(np.all(vectors == -vectors[i], axis=1)).item() for i in EDGE]
        antipodes.append(tuple(reversed(pairs)))
    if antipodes[0] != antipodes[1]:
        raise ArithmeticError("The two triplets have different antipodes")
    inverse = tuple(map(int, antipodes[0]))
    for term, conjugate in zip(law.cell_seam_terms(EDGE), law.cell_seam_terms(inverse), strict=True):
        close(term + conjugate, 0)

    records = []
    for edge in edges:
        banks = read_banks(branches(edge), inputs, meter)
        before_turn = read_banks(branches(edge, turn_enabled=False), inputs, meter)
        # A reversed preparation changes only a scalar sign after either sharp
        # comparison projector. Sector commitments retain both address words.
        close(banks[0], banks[1])
        for cold_bank in before_turn:
            close(cold_bank, turn_off)
        close(banks[0], turn_prediction(edge, basis))
        close(banks.sum(axis=(2, 3)), .5)
        close(banks[:, :, :3, 3:].sum(axis=(2, 3)), .25)
        close(banks[:, :, 3:, :3].sum(axis=(2, 3)), .25)
        close(banks[:, 0], before_turn[:, 0])
        weight_by_sign = banks[0][:, excited].sum(axis=1)
        orbital_gain = np.sum((banks[0] - before_turn[0]) * energy, axis=(1, 2))
        close(orbital_gain[0], 0)
        close(orbital_gain.sum(), np.sum(banks[0] * energy))
        records.append({
            "edge": list(edge),
            "native_sign_left_level_right_level": banks[0].tolist(),
            "positive_probability_by_sign": weight_by_sign.tolist(),
            "orbital_gain_by_sign": orbital_gain.tolist(),
        })

    silent = {EDGE, inverse}
    for row in records:
        if tuple(row["edge"]) in silent:
            close(row["positive_probability_by_sign"], 0)
            close(row["orbital_gain_by_sign"], 0)
    active = [r for r in records if tuple(r["edge"]) not in silent]
    probabilities = [sum(r["positive_probability_by_sign"]) for r in active]
    gains = [sum(r["orbital_gain_by_sign"]) for r in active]
    if min(probabilities) <= ATOL or min(gains) <= ATOL:
        raise ArithmeticError("An additional contact preserves both cold stocks")
    return {
        "summary": {
            "internal_seams": len(law.LABELLING), "directed_offers": len(edges),
            "source_clock_seam": list(EDGE), "sector_relative_levels": levels.tolist(),
            "cold_preserving_offers": [list(edge) for edge in sorted(silent)],
            "exciting_offers": len(active),
            "positive_probability_range_on_exciting_offers": [min(probabilities), max(probabilities)],
            "orbital_gain_range_on_exciting_offers": [min(gains), max(gains)],
        },
        "level_order": ["clear ground", "clear middle", "clear upper",
                        "marked ground", "marked middle", "marked upper"],
        "energy_unit": "registered source-generator phase per native (0,1) exposure",
        "probability_unit": "per prepared two-stock offer at the specified oriented edge",
        "sign_order": ["plus", "minus"],
        "host_sectors": [0, 1],
        "source_enrollments": [[0, 1], [1, 0]],
        "uncoupled_left_level_right_level_by_enrollment": idle.tolist(),
        "turn_off_sign_left_level_right_level_both_enrollments_all_edges": turn_off.tolist(),
        "offers_for_either_enrollment": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include all terminal banks and controls")
    args = parser.parse_args()
    results = run()
    print(json.dumps(results if args.full else results["summary"], indent=2, allow_nan=False))
