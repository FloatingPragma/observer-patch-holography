"""Two simultaneous material contacts and an intervening electric seam measurement."""

from collections import deque
from fractions import Fraction
from itertools import product
import json
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
import sympy as sp

from ....electric import CHARGE_THIRDS
from ...row_13.grouping_records.exterior import exchange, selected_path

HERE = Path(__file__).resolve().parent
N = 1 << 20
K = Fraction(80, 81)


def swap(state, edge, colour=1):
    if colour == 1:
        return exchange(state, edge)
    # Comparison law: the same booked permutation with its own charge difference.
    labels, links = map(list, state)

    def q(label):
        return colour if 1 <= label <= 3 else CHARGE_THIRDS[label]

    links[edge] += q(labels[edge + 1]) - q(labels[edge])
    labels[edge], labels[edge + 1] = labels[edge + 1], labels[edge]
    return tuple(labels), tuple(links)


def orbit(word, colour=1):
    seed = (tuple(word), (0, 0))
    states = [seed]
    unseen = deque([seed])
    while unseen:
        current = unseen.popleft()
        for edge in (0, 1):
            target = swap(current, edge, colour)
            if target not in states:
                states.append(target)
                unseen.append(target)
    assert len(set(w for w, e in states)) == len(states)
    ops = []
    for edge in (0, 1):
        m = sp.zeros(len(states))
        for i, s in enumerate(states):
            m[states.index(swap(s, edge, colour)), i] = 1
        ops.append(m)
    return states, *ops


def simplify_matrix(matrix):
    return matrix.applyfunc(lambda e: sp.simplify(sp.expand_complex(e)))


def evolution(a, b):
    ident = sp.eye(a.rows)
    assert a * a == b * b == ident and a * b * a == b * a * b
    h = ident - (a + b) / 2
    roots = [sp.Integer(0), sp.Rational(1, 2), sp.Rational(3, 2), sp.Integer(2)]
    half = sp.zeros(a.rows)
    for r in roots:
        projector = ident
        for s in roots:
            if s != r:
                projector = projector * (h - s * ident) / (r - s)
        half += (sp.cos(2 * sp.pi * r / 3) - sp.I * sp.sin(2 * sp.pi * r / 3)) * projector
    half = simplify_matrix(half)
    mirror = a * b * a
    omega = (-1 - sp.I * sp.sqrt(3)) / 2
    assert simplify_matrix(half * half - (ident + mirror) / 2 - omega * (ident - mirror) / 2) == sp.zeros(
        a.rows
    )
    return half


def exact_checks():
    # The regular representation on three distinct labels proves the group-algebra identity.
    checks = []
    for word in ((1, 3, 2), (1, 4, 2), (1, 5, 2), (4, 5, 4)):
        states, a, b = orbit(word)
        half = evolution(a, b)
        middle = word[1]
        near = sp.diag(*[int(w[0] == middle) for w, e in states])
        missed = sp.diag(*[int(w[1] != middle) for w, e in states])
        amplitude = missed * half * near * half[:, 0]
        coefficient = sp.simplify((amplitude.H * amplitude)[0] * 4)
        assert coefficient == sp.Rational(80, 81)
        checks.append({"labels": word, "joint_words": len(states), "transfer_coefficient": str(coefficient)})
    for word in product(range(1, 6), repeat=3):
        states, a, b = orbit(word)
        assert a * b * a == b * a * b
        for col, (labels, electric) in enumerate(states):
            row = next(i for i in range(a.rows) if (a * b * a)[i, col] == 1)
            final, flux = states[row]
            assert final == (labels[2], labels[1], labels[0])
            if CHARGE_THIRDS[labels[0]] == CHARGE_THIRDS[labels[2]]:
                assert flux == electric
    return checks


def direct_probability(word, angle, colour=1):
    states, a, b = orbit(word, colour)
    h = np.eye(a.rows) - (np.asarray(a, float) + np.asarray(b, float)) / 2
    half = expm(-2j * pi * h / 3)
    pulse = np.exp(1j * angle * np.array([e[0] for w, e in states], float))
    final = half @ (pulse * half[:, 0])
    return float(sum(abs(v) ** 2 for (w, e), v in zip(states, final) if w[1] != word[1]))


def endpoint_pointer():
    rng = np.random.default_rng(2026121082)
    states, a, b = orbit((1, 3, 2))
    h = np.eye(6) - (np.asarray(a, float) + np.asarray(b, float)) / 2
    outputs = {}
    for periods in (0, 1, 2, 3):
        v = expm((-4j * pi * periods / 3) * h)[:, 0]
        click = {}
        for (w, e), u in zip(states, v):
            if abs(u) > 1e-12:
                click[w] = u
                assert e == (0, 0) and w[1] == 3
        same = click.get((1, 3, 2), 0)
        other = click.get((2, 3, 1), 0)
        xy = [abs((other + sign * 1j * same) / 2) ** 2 for sign in (-1, 1)]
        data = [abs(other) ** 2, *xy]
        if periods == 1:
            assert np.allclose(data, [0.75, (2 - sqrt(3)) / 8, (2 + sqrt(3)) / 8])
        outputs[str(periods)] = {
            "exchange_probability": round(float(data[0]), 9),
            "joint_X_Yplus_and_X_Yminus_probabilities": [round(float(p), 9) for p in xy],
            "simulated_clicks_in_separate_banks": [int(rng.binomial(N, min(1, p))) for p in data],
        }
    return outputs


def threshold_probability(word, colour=1):
    states, a, b = orbit(word, colour)
    half = evolution(a, b)
    register = half[:, 0]
    weak_gap = CHARGE_THIRDS[4] - CHARGE_THIRDS[5]
    # Each end reads the square of the change from the initial link, in the same native units.
    # The level is fixed by the weak transfer alone. No fractional candidate value enters it.
    squared = [abs(v) ** 2 for v in register]
    visits = sp.simplify(sum(p for (w, e), p in zip(states, squared) if w[0] == word[1]))
    exceeds = sp.simplify(sum(p for (w, e), p in zip(states, squared) if 2 * e[0] ** 2 > weak_gap**2))
    assert visits == sp.Rational(4, 9)
    return float(exceeds)


def calibration_check():
    cases = {
        "weak_gap": ((4, 5, 4), 1),
        "colour_upper": ((1, 4, 2), 1),
        "colour_lower": ((1, 5, 2), 1),
        "largest_phase_alias_colour_upper": ((1, 4, 2), 37),
    }
    rng = np.random.default_rng(2026121084)
    result = {}
    for label, (word, colour) in cases.items():
        p = threshold_probability(word, colour)
        assert p == (0 if label == "colour_upper" else 4 / 9)
        result[label] = {"probability": p, "clicks": int(rng.binomial(12, p))}
        if p > 0:
            assert result[label]["clicks"] > 0
    return {"shots_per_setting": 12, "readings": result, "null_probability_if_above_threshold": (5 / 9) ** 12}


def seam_readings():
    # Calibrate with upper–lower weak contrast. Simulate raw dressed charged swaps separately.
    refs = {"colour_centre": (1, 3, 2), "weak_scale": (4, 5, 4), "upper": (1, 4, 2), "lower": (1, 5, 2)}
    readings = {}
    rng = np.random.default_rng(2026121083)
    for name, angle in (("idle", 0), ("train", pi / 6), ("double", pi / 3), ("one_third", pi / 18)):
        banks = {}
        for ref, word in refs.items():
            p = direct_probability(word, angle)
            d = CHARGE_THIRDS[word[0]] - CHARGE_THIRDS[word[1]]
            assert abs(p - float(K) * sin(angle * d / 2) ** 2) < 1e-12
            banks[ref] = {"probability": round(p, 10), "wrong_middle_clicks": int(rng.binomial(N, p))}
        readings[name] = banks
    # Simultaneous absolute sampling error for all 16 frequency banks.
    eps = sqrt(log(2 * 16 / 0.009) / (2 * N))

    def interval(bank, ref):
        mean = readings[bank][ref]["wrong_middle_clicks"] / N
        return max(0, mean - eps), min(float(K), mean + eps)

    def first_angle(bank, ref):
        return [acos(1 - 2 * p / float(K)) for p in interval(bank, ref)]

    phi = first_angle("train", "weak_scale")
    t = first_angle("train", "upper")

    # The weak-reference first rising lobe fixes the positive dial orientation.
    # For the two possible principal signs all resulting arguments lie between 0 and pi.
    def check_prediction(x, y, ref, bank):
        assert 0 < x < y < pi
        lo, hi = [float(K) * (1 - cos(arg)) / 2 for arg in (x, y)]
        left, right = interval(bank, ref)
        return lo, hi, (lo <= right and left <= hi)

    positive = check_prediction(phi[0] + t[0], phi[1] + t[1], "lower", "train")
    negative = check_prediction(phi[0] - t[1], phi[1] - t[0], "lower", "train")
    assert positive[2] and not negative[2]
    principal = [t[0] / phi[1], t[1] / phi[0]]
    lower = first_angle("train", "lower")
    # The weak threshold alone selects this monotone cosine branch for every real candidate charge.
    assert (1 + 1 / sqrt(2)) * phi[1] < pi and (1 - 1 / sqrt(2)) * phi[0] > 0
    absolute = [lower[0] / phi[1] - 1, lower[1] / phi[0] - 1]
    unobserved_upper = {}
    for bank, scale in (("train", 1), ("double", 2), ("one_third", 1 / 3)):
        forecast = check_prediction(scale * (lower[0] - phi[1]), scale * (lower[1] - phi[0]), "upper", bank)
        assert forecast[2]
        unobserved_upper[bank] = {"forecast": forecast[:2], "observed": interval(bank, "upper")}
    held = {}
    for ref in ("upper", "lower"):
        lo, hi = interval("train", ref)
        assert hi < float(K) / 2 or lo > float(K) / 2
        band = sorted(4 * q * (1 - q / float(K)) for q in (lo, hi))
        mine = interval("double", ref)
        assert band[1] >= mine[0] and mine[1] >= band[0]
        held[ref] = {"forecast": band, "observed": mine}
    alternatives = {}
    for q in (-2, 4, 13, 37):
        results = {}
        for name, angle in (("train", pi / 6), ("double", pi / 3), ("one_third", pi / 18)):
            results[name] = [round(direct_probability(refs[ref], angle, q), 10) for ref in ("upper", "lower")]
        alternatives[str(q)] = results
    actual = {
        key: [readings[key][s]["probability"] for s in ("upper", "lower")]
        for key in ("train", "double", "one_third")
    }
    assert alternatives["13"]["train"] == actual["train"] and alternatives["13"]["double"] == actual["double"]
    assert alternatives["13"]["one_third"] != actual["one_third"] and alternatives["37"] == actual
    return {
        "banks": readings,
        "joint_99_error_radius": eps,
        "first_lobe_weak_angle": phi,
        "global_charge_interval_from_threshold_weak_and_lower_alone": absolute,
        "all_upper_curves_predicted_without_an_upper_phase_count": unobserved_upper,
        "signed_colour_in_weak_units_principal_99": principal,
        "lower_with_plus_solution": positive,
        "lower_with_minus_solution": negative,
        "held_forecasts_from_training_only": held,
        "alternative_colour_charges_in_thirds": alternatives,
    }


def report():
    return {
        "source": selected_path(),
        "shots_per_independent_bank": N,
        "reconstruction": exact_checks(),
        "endpoint_readings": endpoint_pointer(),
        "seam_phase": seam_readings(),
        "weak_threshold": calibration_check(),
    }


if __name__ == "__main__":
    data = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        assert data == (HERE / "readings.json").read_text()
        print(
            "Verified the remote endpoint operation, 125 dressed input words and the held seam-phase comparisons."
        )
    else:
        print(data, end="")
