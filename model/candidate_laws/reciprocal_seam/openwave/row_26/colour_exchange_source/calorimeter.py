"""Weigh all ten contacts and infer the three-site preparation at a single blue counter."""

import argparse
from fractions import Fraction
from itertools import combinations, permutations
import json
from math import ceil, factorial, floor, log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS, swap_term
from .native import ring_addresses
from .probe import input_record


HERE = Path(__file__).resolve().parent
BLUE_LAUNCH = 5
RECEIVER = 4
SOURCE = (0, 1, 2)
MARKS = tuple(range(2, 19, 2))
PAIRS = tuple(combinations(SOURCE, 2))
GRID = 10**12
ORDER = 152
SHOTS = 2**21
SEED = 26031102
LOG_TAIL = log(4000)  # two-sided failure probability 0.0005 per reported interval


def contact_sector():
    """Restrict the actual exchanged words to one green and one blue among reds."""
    sites = range(len(ring_addresses()))
    placements = list(permutations(sites, 2))
    index = {word: i for i, word in enumerate(placements)}
    swaps = np.empty((len(sites), len(placements)), dtype=int)
    assert CHARGE_THIRDS[1:4] == (1, 1, 1)
    for j, (green, blue) in enumerate(placements):
        labels = [1] * len(sites)
        labels[green], labels[blue] = 2, 3
        for a in sites:
            b = (a + 1) % len(sites)
            term = swap_term(labels[a], labels[b], 0)
            assert term.flux == 0 and term.amplitude == 1
            changed = labels.copy()
            changed[a], changed[b] = term.left, term.right
            swaps[a, j] = index[changed.index(2), changed.index(3)]
    ids = np.arange(len(placements))
    assert np.all(swaps[np.arange(len(sites))[:, None], swaps] == ids)
    # H is one half the graph Laplacian. Every tagged word has at most four unlike bonds.
    assert max(np.sum(swaps != ids, axis=0)) == 4
    return placements, swaps


def local_weighing(swaps, placements):
    """Odd-bond odds on independently prepared copies. Read every gateway, including both cuts."""
    rows = {}
    rng = np.random.default_rng(SEED)
    for other in (1, 2):
        i, j = [placements.index((g, BLUE_LAUNCH)) for g in (0, other)]
        for sign in (1, -1):
            # Integer amplitudes and squared norm two.
            v = np.zeros(len(placements), dtype=int)
            v[i], v[j] = 1, sign
            numerators = [(2 - int(v @ v[sw])) for sw in swaps]
            rows[f"sites_0_{other}_{'even' if sign == 1 else 'odd'}"] = [Fraction(k, 4) for k in numerators]
    # Exact real and imaginary amplitudes for the independent three-site test.
    real = np.zeros(len(placements), dtype=int)
    imag = real.copy()
    real[[placements.index((g, BLUE_LAUNCH)) for g in (0, 1)]] = 1
    imag[placements.index((2, BLUE_LAUNCH))] = 1
    rows["held_three_site_source"] = [
        Fraction(3 - int(real @ real[sw] + imag @ imag[sw]), 6) for sw in swaps
    ]
    banks = {}
    for label, odds in rows.items():
        counts = [int(rng.binomial(SHOTS, float(p))) for p in odds]
        mean = sum(counts) / SHOTS
        banks[label] = dict(
            odd_probability_by_bond=list(map(str, odds)), raised_counts=counts,
            total_exchange=mean, exact_exchange=str(sum(odds)),
            interval=interval(mean, sampling_half_width(10)),
        )
    return banks


def centered_powers(swaps, initial):
    """Integer columns of (2 H - 4 I)^j. Its norm is at most four by the Laplacian bound."""
    n = len(initial)
    ids = np.arange(n)
    moving = [np.flatnonzero(row != ids) for row in swaps]
    degrees = np.sum(swaps != ids, axis=0)
    powers = [initial.astype(object)]
    for _ in range(ORDER):
        last = powers[-1]
        following = (degrees[:, None] - 4) * last
        for row, active in zip(swaps, moving, strict=True):
            following[active] -= last[row[active]]
        powers.append(following)
    return powers


def grid_effect(powers, placement_rows, dwell):
    """Integer Taylor enclosure for V* U* P_blue U V, with a common irrelevant phase."""
    # U = exp(-it K/2), K = 2 H - 4 I. For self-adjoint K the integral
    # exponential remainder on the real time axis is bounded without exp(2t).
    tail = Fraction((2 * dwell) ** (ORDER + 1), factorial(ORDER + 1))
    assert (2 * tail + tail**2) * GRID < Fraction(1, 2)
    normalizer = 2**ORDER * factorial(ORDER)
    real = np.zeros((len(placement_rows), len(SOURCE)), dtype=object)
    imag = real.copy()
    coefficient = normalizer
    for j, power in enumerate(powers):
        block = coefficient * power[placement_rows]
        if j % 4 in (1, 2):
            block = -block
        if j % 2:
            imag += block
        else:
            real += block
        if j < ORDER:
            coefficient = coefficient * dwell // (2 * (j + 1))
    re = real.T @ real + imag.T @ imag
    im = real.T @ imag - imag.T @ real
    entries = [*re.diagonal(), *(re[a, b] for a, b in PAIRS), *(im[a, b] for a, b in PAIRS)]
    # Each returned component differs from the exact entry by less than 1/GRID.
    return [round(Fraction(int(entry) * GRID, normalizer**2)) for entry in entries]


def held_control(row):
    """Parity launches two sites apart have identical reductions on every adjacent pair."""
    # p_even,p_odd = [E00+E22 +/- 2 Re E02]/2.
    a = Fraction(row[0] + row[2], 2 * GRID)
    b = Fraction(row[4], GRID)
    return [float(a + b), float(a - b)]


def compatible_blue_range(row, populations, rho01, rho12):
    """Sharp probability interval compatible with complete initial adjacent-pair tomography."""
    p0, p1, p2 = map(sp.Rational, populations)
    if min(p0, p1, p2) < 0 or p0 + p1 + p2 != 1:
        raise ValueError("Source populations must be probabilities.")
    if p1 == 0:
        if rho01 != 0 or rho12 != 0:
            raise ValueError("An empty middle site has zero adjacent coherences.")
        center = 0
        radius = sp.sqrt(p0 * p2)
    else:
        left, right = p0 - abs(rho01)**2 / p1, p2 - abs(rho12)**2 / p1
        if min(left, right) < 0:
            raise ValueError("Incompatible adjacent-pair coherences.")
        center = rho01 * rho12 / p1
        radius = sp.sqrt(left * right)
    diag = sum(x*p for x, p in zip(row[:3], (p0, p1, p2), strict=True))
    e01, e02, e12 = [r + sp.I*i for r, i in zip(row[3:6], row[6:], strict=True)]
    mid = diag + 2 * sp.re(e01.conjugate()*rho01 + e12.conjugate()*rho12 + e02.conjugate()*center)
    width = 2 * abs(e02) * radius
    return ((mid - width) / GRID, (mid + width) / GRID)


def interval(value, half):
    return [floor((value - half) * 10**7) / 10**7, ceil((value + half) * 10**7) / 10**7]


def sampling_half_width(squared_weight_sum):
    """Two-sided Hoeffding allowance for independent equal-sized binary banks."""
    return sqrt(float(squared_weight_sum) * LOG_TAIL / (2 * SHOTS))


def run():
    binding = input_record()
    placements, swaps = contact_sector()
    weigh = local_weighing(swaps, placements)
    initial = np.zeros((len(placements), len(SOURCE)), int)
    for i in SOURCE:
        initial[placements.index((i, BLUE_LAUNCH)), i] = 1
    powers = centered_powers(swaps, initial)
    exterior = [i for i, (_, b) in enumerate(placements) if b == RECEIVER]
    grid = [grid_effect(powers, exterior, t) for t in MARKS]
    response = sp.Matrix(grid) / GRID
    inverse = response.inv()
    inverse_inf = max(sum(map(abs, inverse.row(i))) for i in range(inverse.rows))
    assert inverse_inf * 9 / GRID < sp.Rational(1, 10**8)
    held = grid_effect(powers, exterior, 5)
    fixed_row = grid[MARKS.index(4)]
    matched = held_control(fixed_row)
    limits = compatible_blue_range(fixed_row, (Fraction(1, 2), 0, Fraction(1, 2)), 0, 0)
    # Each arm uses the mean of two diagonal entries and one real coherence.
    # Test the deterministic contrast even allowing 2/GRID error in each arm.
    assert matched[0] - matched[1] + 4/GRID < 0
    rng = np.random.default_rng(SEED + 1)
    control_counts = [int(rng.binomial(SHOTS, p)) for p in matched]

    # The deposited held input (1,1,i)/sqrt(3) tests both quadratures.
    features = sp.Matrix([1, 1, 1, 2, 0, 0, 0, -2, -2]) / 3
    odds = response * features
    counts = [int(rng.binomial(SHOTS, float(p))) for p in odds]
    rates = sp.Matrix(counts) / SHOTS
    # For the experiment's fixed-point samplers p is rounded to the above grid.
    # A true ideal-effect p is within 9/GRID. Propagate this deterministic allowance.
    weight_error = 9 / GRID
    checks = {}
    for label, target, offset in (
        ("all_bond_exchange", sp.Matrix([0, 0, 0, -1, 0, -1, 0, 0, 0]) / 2, 2),
        ("held_blue_probability_at_5", sp.Matrix(held) / GRID, 0),
    ):
        weights = inverse.T * target
        estimate = float(offset + weights.dot(rates))
        # Independent bounded-score sums across the nine exposure banks.
        width = sampling_half_width(weights.dot(weights))
        systematic = weight_error * (1 + sum(map(abs, map(float, weights))))
        checks[label] = dict(
            offset=offset,
            weights=[round(float(x), 10) for x in weights],
            receiver_estimate=round(estimate, 10),
            interval=interval(estimate, width + systematic),
            ideal_value=round(float(offset + target.dot(features)), 10),
        )
    held_count = int(rng.binomial(SHOTS, float((sp.Matrix(held) / GRID).dot(features))))
    measured = held_count / SHOTS
    half = sampling_half_width(1) + weight_error
    feature_intervals = []
    for i in range(9):
        weights = inverse.row(i)
        fitted = float(weights.dot(rates))
        width = sampling_half_width(weights.dot(weights))
        feature_intervals.append(interval(fitted, width + weight_error * float(sum(map(abs, weights)))))
    contrast = (control_counts[0] - control_counts[1]) / SHOTS
    direct_half = sampling_half_width(2) + 4 / GRID
    return dict(
        provenance="Numerical outcome laws and seeded binomial sampling illustrations.",
        release=binding["release"], run=binding["run"],
        enrollment_manifest_sha256=binding["manifest_sha256"],
        enrollment_sha256=binding["enrollment_sha256"],
        joint_collider_preparation_sha256=binding["joint_collider_preparation_sha256"],
        collider_commit=binding["collider_commit"], wasm_sha256=binding["wasm_sha256"],
        ring=binding["ordered_observers"], single_colour_labels=[1, 2, 3],
        blue_booking=BLUE_LAUNCH, blue_receiver=RECEIVER, source_sites=list(SOURCE),
        shots_per_bank=SHOTS, seed_local_work=SEED, seed_receiver=SEED + 1,
        local_work=weigh,
        separated_parity_control=dict(
            dwell=4, even_odd_blue_probabilities=matched, counts=control_counts,
            even_minus_odd_interval=interval(contrast, direct_half),
            uniform_half_exchange_even_odd=held_control(grid[MARKS.index(2)]),
            attainable_extrema_from_all_adjacent_marginals=[round(float(p), 12) for p in limits],
        ),
        receiver_tomography=dict(
            dwells=list(MARKS), receiver_address=int(ring_addresses()[RECEIVER]),
            feature_order=["p0", "p1", "p2", "2Re01", "2Re02", "2Re12", "2Im01", "2Im02", "2Im12"],
            denominator=GRID, effect_rows=grid, entry_error_less_than=1 / GRID,
            exact_polynomial_order=ORDER, inverse_infinity_norm_upper=int(ceil(inverse_inf)),
            true_effects_rank=9,
        ),
        held_source=dict(amplitudes_over_sqrt3=["1", "1", "i"],
                         computed_bank_probabilities_rounded_to_10_places=[round(float(p), 10) for p in odds],
                         tomography_counts=counts,
                         feature_intervals=feature_intervals,
                         reconstructions=checks, held_dwell=5, held_effect=held,
                         held_count=held_count, held_interval=interval(measured, half)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = run()
    if args.verify:
        if output != json.loads((HERE / "calorimeter.json").read_bytes()):
            raise ValueError("Calorimeter receipt mismatch.")
        print("Verified the ten-bond work meter, exterior blue controls and single-receiver tomography.")
    else:
        print(json.dumps(output, indent=2))
