"""Can the three placements of the weak constituent encode three protected flavours?"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS, swap_term
from ....engine import native_inputs
from ...row_13.grouping_records.exterior import RUNS, antisymmetrize, exchange, selected_path


HERE = Path(__file__).resolve().parent


def odd_probability(column, source_turns, first_seam_turns, edge=0, interchange=False):
    """Phase both source links, optionally swap the far pair, then turn and read the near link."""
    phases = {}
    for state, amplitude in column.items():
        total_source_phase = source_turns * sum(state[1])
        arriving = exchange(state, 1) if interchange else state
        phases[arriving] = (amplitude, total_source_phase + first_seam_turns * arriving[1][0])
    correlations = Counter()
    for state, (amplitude, phase) in phases.items():
        other_amplitude, other_phase = phases.get(exchange(state, edge), (0, 0))
        correlations[(phase - other_phase) % 1] += amplitude * other_amplitude
    norm = sum(a**2 for a in column.values())
    expectation = sum(c * sp.cos(2 * sp.pi * t) for t, c in correlations.items()) / norm
    return sp.simplify((1 - expectation) / 2)


def commutant_dimension(matrices):
    units = []
    for row, col in product(range(3), repeat=2):
        m = sp.zeros(3)
        m[row, col] = 1
        units.append(sp.Matrix.vstack(*[(m * a - a * m).reshape(9, 1) for a in matrices]))
    return 9 - sp.Matrix.hstack(*units).rank()


def placement_action(column, weak):
    """Each basis vector contains the two colour permutations with their actual exterior signs."""
    swaps = []
    for edge in (0, 1):
        action = sp.zeros(3)
        for state, sign in column.items():
            target = exchange(state, edge)
            j, k = state[0].index(weak), target[0].index(weak)
            amplitude = sign * column[target]  # coefficient in the destination's signed basis
            assert action[k, j] in (0, amplitude)
            action[k, j] = amplitude
        assert action.T * action == sp.eye(3)
        swaps.append(action)
    observes_first = sp.diag(1, 0, 0)
    return [commutant_dimension(swaps), commutant_dimension([*swaps, observes_first])]


def sector(colours, weak):
    word = (*colours, weak)
    column = antisymmetrize(word)
    assert len(column) == 6
    contrast = CHARGE_THIRDS[colours[0]] - CHARGE_THIRDS[weak]
    assert all(sum(CHARGE_THIRDS[i] for i in state[0]) == 2 + CHARGE_THIRDS[weak] for state in column)
    assert all(sum(flux) == contrast * (labels.index(weak) - 2) for labels, flux in column)
    assert all(flux[0] == -contrast * int(labels.index(weak) == 0) for labels, flux in column)
    # With the one-third turn, contrasts 1 and 4 give the same placement phase.
    settings = {
        "idle": Fraction(0),
        "first_seam_plus_quarter": Fraction(1, 4),
        "first_seam_minus_quarter": Fraction(-1, 4),
        "charge_normalized_plus_quarter": Fraction(1, 4 * contrast),
    }
    rows = {}
    for label in (0, 1, -1):
        phase = Fraction(label, 3)
        values = {k: odd_probability(column, phase, t) for k, t in settings.items()}
        assert values["idle"] == (1 if label == 0 else sp.Rational(1, 2))
        assert odd_probability(column, phase, 0, edge=1) == values["idle"]
        for name, t in settings.items():
            # Independent three-position calculation. The first seam swaps positions 0 and 1.
            pos_phase = 2 * sp.pi * (contrast * t + phase)
            expected = sp.Rational(2, 3) + sp.cos(pos_phase) / 3
            assert sp.simplify(values[name] - expected) == 0
        held = odd_probability(column, phase, settings["charge_normalized_plus_quarter"], interchange=True)
        assert held == odd_probability(column, -phase, settings["charge_normalized_plus_quarter"])
        values["far_exchange_before_normalized_read"] = held
        rows[str(label)] = {k: str(v) for k, v in values.items()}
    dims = placement_action(column, weak)
    assert dims == [2, 1]
    return {
        "colour_pair": colours,
        "weak_label": weak,
        "charge_thirds": 2 + CHARGE_THIRDS[weak],
        "charge_contrast_on_exchange": contrast,
        "probability_of_odd_2_5_exchange": rows,
        "commutant_dimensions_swaps_then_swaps_plus_local_type": dims,
    }


def four_owner_swap(state, edge):
    if edge < 2:
        return exchange(state, edge)
    word, flux = map(list, state)
    term = swap_term(word[1], word[3], flux[2])
    assert term.amplitude == 1 and term.collar is None
    word[1], word[3], flux[2] = term.left, term.right, term.flux
    return tuple(word), tuple(flux)


def signed_projector(column, a, b):
    result = Counter()
    paths = [(), (a,), (b,), (a, b), (b, a), (a, b, a)]
    for state, coefficient in column.items():
        for path in paths:
            target = state
            for edge in path:
                target = four_owner_swap(target, edge)
            result[target] += coefficient * (-1) ** len(path)
    return {s: c for s, c in result.items() if c}


def four_owner_check():
    with np.load(RUNS / "level1-seed2026120113.npz", allow_pickle=False) as data:
        rows = data["primary_rows"]
        peers, _ = native_inputs(data["neighbors"], data["reverse"], rows)
        candidates = sorted(
            {
                i
                for j in (2, 5)
                for _, i in peers[j]
                if i not in (2, 5, 7)
                and tuple(rows[i, :4]) == (1, 1, 1, 255)
                and all((state >> 4) in (0, 3) for state in rows[i, 4:7])
            }
        )
        assert candidates[0] == 21 and 21 in [peer for slot, peer in peers[5]]
        path_record = list(map(int, rows[21, :7]))

    def norm(column):
        return sum(x * x for x in column.values())

    result = {}
    for weak in (4, 5):
        initial = {((1, 2, weak, 3), (0, 0, 0)): 1}
        colours = signed_projector(initial, 0, 2)
        joint = signed_projector(colours, 0, 1)
        assert len(colours) == 6 and len(joint) == 18
        assert Fraction(norm(colours), 36) == Fraction(1, 6)
        assert Fraction(norm(joint), 36 * norm(colours)) == Fraction(1, 3)
        weights = []
        for j in range(3):
            block = {state: c for state, c in joint.items() if state[0][j] == weak}
            assert len(block) == 6 and len({flux for _, flux in block}) == 1
            signed = []
            for (word, flux), coefficient in block.items():
                labels = [i for i in word if i != weak]
                inversions = sum(i > k for i, k in combinations(labels, 2))
                signed.append(coefficient * (-1) ** inversions)
                assert sum(CHARGE_THIRDS[i] for i in word) == 3 + CHARGE_THIRDS[weak]
                assert flux[2] == 0
            assert len(set(signed)) == 1  # the conditional full three-colour determinant
            weights.append(str(Fraction(norm(block), norm(joint))))
        contrast = 1 - CHARGE_THIRDS[weak]
        turns = Fraction(1, 4 * contrast)
        dial_read = {}
        for phase_index in (1, -1):
            source_turns = Fraction(phase_index, 3)
            p = odd_probability(joint, source_turns, turns)
            inverse = odd_probability(joint, source_turns, -turns)
            held = odd_probability(joint, source_turns, turns, interchange=True)
            assert held == inverse and sp.simplify(p + inverse) == sp.Rational(4, 3)
            dial_read[str(phase_index)] = [str(p), str(inverse), str(held)]
        # An unread, projective which-type record removes the off-diagonal position blocks.
        # Each edge has one fixed position and two positions that it exchanges.
        dephased = sum(
            Fraction(1, 3)
            * odd_probability({state: c for state, c in joint.items() if state[0][j] == weak}, 0, turns)
            for j in range(3)
        )
        assert dephased == sp.Rational(2, 3)
        result[str(weak)] = {
            "total_charge_thirds": 3 + CHARGE_THIRDS[weak],
            "conditional_colour_singlet_positions": weights,
            "joint_sharp_stock_and_flux_branches": len(joint),
            "spectator_seam_write_thirds": 0,
            "normalized_dial_forward_reverse_far_swap_reads": dial_read,
            "dephased_placement_read": str(dephased),
        }
    return {
        "spectator_owner": candidates[0],
        "other_eligible_spectators": candidates[1:],
        "spectator_archived_prefix": path_record,
        "seam_orientation": [[2, 5], [5, 7], [5, 21]],
        "first_colour_herald_on_sharp_words": "1/6",
        "placement_herald_given_colour_herald": "1/3",
        "weak_components": result,
    }


def shots():
    # Threshold on the number of odd comparisons in independent copies.
    high, low = (4 + 3**0.5) / 6, (4 - 3**0.5) / 6

    def tail(n, p, k):
        return sum(comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k, n + 1))

    for n in range(1, 101):
        for k in range(1, n + 1):
            errors = [1 - tail(n, high, k), tail(n, low, k)]
            if max(errors) <= 0.01:
                return {
                    "minimum_copies_for_single_count_threshold": n,
                    "classify_high_at_or_above": k,
                    "false_low_probability": round(errors[0], 9),
                    "false_high_probability": round(errors[1], 9),
                }
    raise ValueError("No threshold")


def report():
    source = selected_path()
    sectors = [sector(colours, weak) for colours in combinations((1, 2, 3), 2) for weak in (4, 5)]
    for i in (2, 4):
        for first, other in zip(sectors[:2], sectors[i : i + 2]):
            assert first["probability_of_odd_2_5_exchange"] == other["probability_of_odd_2_5_exchange"]
    rng = np.random.default_rng(20261210)
    panel = sectors[0]["probability_of_odd_2_5_exchange"]
    clicks = {}
    for k in ("first_seam_plus_quarter", "first_seam_minus_quarter", "far_exchange_before_normalized_read"):
        clicks[k] = {j: int(rng.binomial(256, float(sp.sympify(row[k])))) for j, row in panel.items()}
    closed = four_owner_check()
    neutral = closed["weak_components"]["5"]["normalized_dial_forward_reverse_far_swap_reads"]
    neutral_clicks = {
        k: [int(rng.binomial(256, float(sp.sympify(p)))) for p in v] for k, v in neutral.items()
    }
    return {
        "release": "20261203-electric-seams-v1",
        "source": source,
        "three_owner_alternating_herald_given_three_distinct_sharp_stocks": "1/6",
        "sectors": sectors,
        "colour_singlet_with_common_spectator": closed,
        "upper_pair_discrimination_ideal_calibration": shots(),
        "simulated_odd_clicks_per_256_fresh_upper_preparations": clicks,
        "simulated_neutral_singlet_odd_clicks_per_256_normalized_forward_reverse_far_swap": neutral_clicks,
        "rng_seed": 20261210,
    }


if __name__ == "__main__":
    data = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        assert data == (HERE / "readings.json").read_text()
        print("Verified six charged-swap sectors, all phase controls and the held transfer.")
    else:
        print(data, end="")
