"""Compare two triplet clocks at one port under fixed and changing seam directions."""

import argparse
import json
import math
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.measure import SMALL, angle_of
from model.executable_model import federation
from .__main__ import overlap_records

RECEIPT = Path(__file__).with_name("clock_comparison.json")
SEED = 184503
BOOK_SHOTS = 3 * 2**20
SPIN_SHOTS = 2**27
PREFIX_SHOTS = 2**30
# Two hands, four terminal traces and three full prefix matrices per hand.
SIGNED_MEANS = 2 * (4 * 3 + 3 * 9)


def booked_contrasts(rng):
    """Both hands reuse the published settings; swapping sector labels preserves this calibration."""
    pure = np.diag([1.0, 0, 0, 0, 0, 0])
    return [
        overlap_records(pure, host / 3, rng, BOOK_SHOTS, alpha=0.005)
        for host in law.SECTORS
    ]


def triplet_turn(gates, sector):
    block = slice(3 * sector, 3 * sector + 3)
    turn = gates[sector][block, block]
    np.testing.assert_allclose(turn.imag, 0, atol=2e-14)
    np.testing.assert_allclose(turn.T @ turn, np.eye(3), atol=2e-14)
    np.testing.assert_allclose(np.linalg.det(turn), 1, atol=2e-14, rtol=0)
    return turn.real


def analytic_rate(vectors, edge, s):
    a, b = vectors[list(edge)]
    # Both squared norms are equal for an edge of length two on either shell.
    np.testing.assert_allclose(np.linalg.norm(a + b), np.linalg.norm(np.cross(a, b)))
    return law.THETA * np.linalg.norm(a + b) * s * math.sqrt(4 + s * s) / 8


def census(settings, directions):
    frames = law.port_vectors()
    for frame in frames:
        assert analytic_rate(frame, directions[0], max(law.CONTRAST_RANGE)) < math.pi
    turns = {}
    for s in settings:
        for edge in directions:
            gates = law.seam_kraus(edge, s)
            blocks = [triplet_turn(gates, b) for b in range(2)]
            for b, block in enumerate(blocks):
                np.testing.assert_allclose(
                    angle_of(block),
                    analytic_rate(frames[b], edge, s),
                    atol=2e-14,
                    rtol=0,
                )
            turns[s, edge] = blocks
    lo, hi = settings
    expected = hi * math.sqrt(4 + hi**2) / (lo * math.sqrt(4 + lo**2))
    largest = 0.0
    for edge in directions:
        for b in (0, 1):
            np.testing.assert_allclose(
                angle_of(turns[lo, edge][b]),
                angle_of(turns[lo, directions[0]][b]),
                atol=2e-14,
                rtol=0,
            )
            ratio = angle_of(turns[hi, edge][b]) / angle_of(turns[lo, edge][b])
            largest = max(largest, abs(ratio - expected))
    differences = []
    for p in range(12):
        incident = [e for e in directions if p in e]
        for first, second in product(incident, repeat=2):
            readings = [
                angle_of(turns[lo, second][b] @ turns[lo, first][b])
                / angle_of(turns[lo, first][b])
                for b in (0, 1)
            ]
            if first == second:
                np.testing.assert_allclose(readings, [2.0, 2.0], rtol=0, atol=8e-14)
            differences.append(abs(readings[0] - readings[1]))
    return dict(
        directed_seams=len(directions),
        ordered_two_visit_histories=len(differences),
        single_turn_rate_ratio=round(expected, 10),
        common_ratio_error_below_1e_minus_12=largest < 1e-12,
        two_visit_disagreements_above_1e_minus_8=sum(v > 1e-8 for v in differences),
        maximum_two_visit_difference=round(max(differences), 9),
    )


def gateway_comparison(settings):
    """Use the formation experiment's common triplet frame for the two gateway labels."""
    vectors, conjugates = law.port_vectors()
    generators = law.generators(vectors, conjugates)
    responses = {}
    boards = []
    for level in range(3):
        board = federation(level)
        counts = dict(adjacent=0, next_nearest=0, antipodal=0, same_label=0)
        for a, b in board.external:
            p, q = a % 12, b % 12
            if np.array_equal(vectors[p], -vectors[q]):
                kind = "antipodal"
            elif p == q:
                kind = "same_label"
            elif tuple(sorted((p, q))) in law.LABELLING:
                kind = "adjacent"
            else:
                kind = "next_nearest"
            counts[kind] += 1
            terms = law.seam_terms(generators[p], generators[q])
            if kind == "antipodal":
                # Both generators vanish on this pair at every booked contrast.
                np.testing.assert_array_equal(terms, np.zeros_like(terms))
                continue
            angles = []
            for s in settings:
                gates = law.kraus(law.seam_unitary(terms, s))
                angles.append(
                    [angle_of(triplet_turn(gates, sector)) for sector in (0, 1)]
                )
            ratio = np.array(angles[1]) / angles[0]
            if kind in responses:
                np.testing.assert_allclose(ratio, responses[kind], rtol=0, atol=2e-14)
            else:
                responses[kind] = ratio
        boards.append(
            dict(
                cells=board.cells,
                external_seams=len(board.external),
                label_pairs=counts,
            )
        )
    return dict(
        boards=boards,
        high_to_low_turn_ratios_by_triplet={
            k: v.round(10).tolist() for k, v in responses.items()
        },
    )


def spin_bank(sector, history, rng, *, full_matrix=False):
    """Prepare positive spin on each axis. Each analyzer reads fresh copies with the same history."""
    block = slice(3 * sector, 3 * sector + 3)
    shots = PREFIX_SHOTS if full_matrix else SPIN_SHOTS
    counts = []
    for axis in range(3):
        prepared = np.zeros((6, 6), complex)
        prepared[block, block] = SMALL[axis, 2]
        for edge, s in history:
            prepared = law.channel(law.seam_kraus(edge, s), prepared)
        for analyzer in range(3) if full_matrix else (axis,):
            p = [
                law.probability(prepared[block, block], effect)
                for effect in SMALL[analyzer]
            ]
            p.append(law.probability(prepared, law.SECTORS[1 - sector]))
            # Round only for stable seeded draws. All four outcomes stay in each bank.
            p = np.round(np.asarray(p), 13)
            assert min(p) >= 0 and abs(sum(p) - 1) < 5e-13
            counts.append(rng.multinomial(shots, p / p.sum()).tolist())
    return counts


def signed_means(banks, shots):
    data = np.asarray(banks)
    assert data.shape[1] == 4 and np.issubdtype(data.dtype, np.integer)
    assert (data >= 0).all() and (data.sum(axis=1) == shots).all()
    return (data[:, 2] - data[:, 0]) / shots


def component_error(shots):
    # Outcomes lie in [-1,1]. Cover every signed mean jointly, conditional on bookings.
    return math.sqrt(2 * math.log(2 * SIGNED_MEANS / 0.01) / shots) + 1e-12


def trace_angle(trace, error):
    return [
        math.acos(np.clip((v - 1) / 2, -1.0, 1.0))
        for v in (trace + error, trace - error)
    ]


def angle_interval(banks):
    assert len(banks) == 3
    return trace_angle(
        sum(signed_means(banks, SPIN_SHOTS)), 3 * component_error(SPIN_SHOTS)
    )


def normalized(t, base):
    assert base[0] > 0
    return [round(t[0] / base[1] - 1e-9, 9), round(t[1] / base[0] + 1e-9, 9)]


def prefix_comparison(sector, histories, reference_interval, rng):
    counts = {
        name: spin_bank(sector, history, rng, full_matrix=True)
        for name, history in histories.items()
    }
    # Positive spin along input i, read on output j, estimates rotation entry (j,i).
    matrices = {
        name: signed_means(bank, PREFIX_SHOTS).reshape(3, 3).T
        for name, bank in counts.items()
    }
    eps = component_error(PREFIX_SHOTS)
    first = matrices["reference"]
    initial = trace_angle(np.trace(first), 3 * eps)
    # Each matrix error has Frobenius norm <= 3 eps. A rotation has norm sqrt(3).
    relative_trace_error = 6 * math.sqrt(3) * eps + 9 * eps**2
    elapsed = {}
    for name in ("change_seam", "change_seam_and_contrast"):
        incremental = trace_angle(
            np.trace(matrices[name] @ first.T), relative_trace_error
        )
        duration = [a + b for a, b in zip(initial, incremental, strict=True)]
        elapsed[name] = normalized(duration, reference_interval)
    return dict(spin_counts=counts, normalized_elapsed_intervals=elapsed)


def run():
    rng = np.random.default_rng(SEED)
    stocks = booked_contrasts(rng)
    low, high = (math.sqrt(v["phi_estimate"]) for v in stocks)
    directions = sorted(e for edge in law.LABELLING for e in (edge, edge[::-1]))
    report = census((low, high), directions)
    assert report["common_ratio_error_below_1e_minus_12"]
    first, second = [e for e in directions if e[0] == 0][:2]
    histories = {
        "reference": [(first, low)],
        "changed_contrast": [(first, high)],
        "repeat": [(first, low), (first, low)],
        "change_seam": [(first, low), (second, low)],
    }
    panels = []
    for sector in (0, 1):
        records = {name: spin_bank(sector, h, rng) for name, h in histories.items()}
        angles = {k: angle_interval(v) for k, v in records.items()}
        ratios = {
            k: normalized(angles[k], angles["reference"])
            for k in histories
            if k != "reference"
        }
        assert ratios["repeat"][0] <= 2 <= ratios["repeat"][1]
        assert (
            ratios["changed_contrast"][0]
            <= report["single_turn_rate_ratio"]
            <= ratios["changed_contrast"][1]
        )
        panels.append(
            dict(sector=sector, spin_counts=records, normalized_angle_intervals=ratios)
        )
    prefix_histories = {
        "reference": histories["reference"],
        "change_seam": histories["change_seam"],
        "change_seam_and_contrast": [(first, low), (second, high)],
    }
    mixed_time = 1 + report["single_turn_rate_ratio"]
    for sector, panel in enumerate(panels):
        ref = angle_interval(panel["spin_counts"]["reference"])
        panel["prefix_readings"] = prefix_comparison(sector, prefix_histories, ref, rng)
        elapsed = panel["prefix_readings"]["normalized_elapsed_intervals"]
        assert elapsed["change_seam"][0] <= 2 <= elapsed["change_seam"][1]
        assert (
            elapsed["change_seam_and_contrast"][0]
            <= mixed_time
            <= elapsed["change_seam_and_contrast"][1]
        )
        assert elapsed["change_seam"][1] < elapsed["change_seam_and_contrast"][0]
    a, b = [panel["normalized_angle_intervals"]["change_seam"] for panel in panels]
    assert b[1] < a[0]
    return dict(
        seed=SEED,
        booking_shots=BOOK_SHOTS,
        shots_per_spin_axis=SPIN_SHOTS,
        shots_per_prefix_preparation_and_analyzer=PREFIX_SHOTS,
        counts_layout="Preparations x,y,z. Terminal uses the matching analyzer. Each prefix uses x,y,z analyzers for each preparation. Outcomes are spin -1,0,+1,other sector.",
        conditional_simultaneous_confidence=0.99,
        bookings=stocks,
        first_seam=list(first),
        second_seam=list(second),
        census=report,
        intercell_gateways=gateway_comparison((low, high)),
        hands=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif json.loads(RECEIPT.read_bytes()) != json.loads(encoded):
        raise RuntimeError("The two-clock comparison differs from its stored record")
    print(
        json.dumps(
            {
                "census": result["census"],
                "gateways": result["intercell_gateways"],
                "hands": [h["normalized_angle_intervals"] for h in result["hands"]],
                "from_prefixes": [
                    h["prefix_readings"]["normalized_elapsed_intervals"]
                    for h in result["hands"]
                ],
            },
            indent=2,
        )
    )
