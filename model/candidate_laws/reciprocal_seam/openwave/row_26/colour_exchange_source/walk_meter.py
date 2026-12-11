"""Forecast the blue hop range by interference between a bypass and controlled ring swaps.

The commissioned path register starts in u, the uniform superposition over ten
bonds. SELECT applies that path's complete native swap. Its compression to u is
A = I - H/5. For an A-eigenvector v with eigenvalue a, set w = u tensor v and
z = (SELECT w - a w)/sqrt(1-a^2). The projection onto u annihilates z. SELECT
is an involution, so in (w,z) its columns are (a,s),(s,-a), s=sqrt(1-a^2).
The coin reflection leaves w fixed and negates z. Hence (R SELECT)^n has
upper-left entry cos(n arccos a) = T_n(a); a=+1 and -1 are one-dimensional.
By linearity a Ramsey bypass with matched gauge and path references returns
signed pointer mean tr(T_n(A) rho), including the probability of dark outcomes.
Only the selected full swaps and their unchanged gauge words come from the
Collider columns. The path preparation, control, reflection and recombination
are supplied as coherent instruments on replicas of the same prepared ring.
"""

import argparse
from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate
import json
from math import ceil, floor, log, sqrt
from pathlib import Path
from random import Random

import numpy as np
import sympy as sp

from . import energy_record as energy
from . import probe


HERE = Path(__file__).resolve().parent
SCALE = 10**12
MAX_DEPTH = 48
# The support was chosen by an L1 linear program over depths 0..48. The
# certificate below uses rational arithmetic and checks all 49 columns.
DEPTHS = (0, 3, 11, 19, 20, 28, 38, 42, 46)
WEIGHTS = (2459177699964, 211713273394, -107815557464, 29397179808, 50332369624,
           75130611552, 171204539292, -6095789863, 378152033584)
SHOTS = 2**18
SEED = 26031103


def walk_restrictions(twice):
    """Integer recurrence for 10^n V* T_n(I - 2H/10) V."""
    homes = energy.source_columns()
    first = np.eye(len(twice), dtype=int)[:, homes].astype(object)
    scaled = 10 * np.eye(len(twice), dtype=int) - twice
    previous, current = first, scaled @ first
    moments = [sp.eye(len(homes)), sp.Matrix(current[homes, :].tolist()) / 10]
    for depth in range(2, MAX_DEPTH + 1):
        previous, current = current, 2 * scaled @ current - 100 * previous
        moments.append(sp.Matrix(current[homes, :].tolist()) / 10**depth)
    return moments


def fixed_meter(moments, target):
    """Compare the deposited finite reader against the propagated blue effect."""
    rounded = target.applyfunc(lambda x: sp.Rational(round(x * SCALE), SCALE))
    cols = sp.Matrix([energy.reflection_coordinates(m) for m in moments]).T
    active = cols[:, list(DEPTHS)]
    wanted = sp.Matrix(energy.reflection_coordinates(rounded))
    coeff = active.inv() * wanted
    assert [int(round(c * SCALE)) for c in coeff] == list(WEIGHTS)
    # LP dual: the constant reading has no sampling range. Bound the other
    # 48 pairings by one and saturate each selected pairing in its signed direction.
    dual = active.T.inv() * sp.Matrix([0, *(sp.sign(c) for c in coeff[1:])])
    all_pairs = cols.T * dual
    assert all_pairs[0] == 0 and max(abs(x) for x in all_pairs[1:]) == 1
    assert dual.dot(wanted) == sum(map(abs, coeff[1:]))
    effect = sum((sp.Rational(c, SCALE) * moments[n] for c, n in zip(WEIGHTS, DEPTHS, strict=True)),
                 sp.zeros(5))
    err = max(sum(map(abs, row)) for row in (effect - target).tolist())
    # energy.receiver_effects bounds the degree-120 unitary error in the
    # true five-hop score by 1e-65, before the fixed reader approximation.
    err += sp.Rational(1, 10**65)
    err_picohops = int(sp.ceiling(err * SCALE))
    return effect, err_picohops


def draw_blue_histogram(prob, rng):
    """Quantize the held five-hop experiment's ten Born weights to exact integer tickets."""
    scaled = [p * SCALE for p in prob]
    tickets = [floor(x) for x in scaled]
    missing = SCALE - sum(tickets)
    assert 0 <= missing <= len(tickets)
    for i in sorted(range(len(tickets)), key=lambda k: tickets[k] - scaled[k])[:missing]:
        tickets[i] += 1
    assert sum(tickets) == SCALE
    assert all(abs(sp.Rational(k, SCALE) - p) < sp.Rational(2, SCALE) for k, p in zip(tickets, prob, strict=True))
    cumulative = list(accumulate(tickets))
    hist = [0] * len(prob)
    for _ in range(SHOTS):
        hist[bisect_right(cumulative, rng.randrange(SCALE))] += 1
    return hist


def source_comparison(moments, effects, sign, error):
    """Compare the population meter statistic with independent terminal blue probabilities."""
    # The green source is supported at homes 4 and 6. Blue is sharp at 0.
    v = sp.Matrix([0, 1, 0, sign, 0])
    def mean(matrix):
        return Fraction((v.T * matrix * v)[0] / 2)

    bright = [(1 + mean(moments[n])) / 2 for n in DEPTHS[1:]]
    blue = [mean(re) for re, im in effects]
    range_mean = sum(p * min(b, probe.N-b) for b, p in enumerate(blue))
    meter_mean = (WEIGHTS[0] + sum(c*(2*p-1) for c, p in zip(WEIGHTS[1:], bright, strict=True))) / SCALE
    assert 5 * (1 - mean(moments[1])) == 2
    assert all(0 <= p <= 1 for p in bright)
    assert abs(meter_mean-range_mean) + Fraction(1, 10**65) <= Fraction(error, SCALE)
    return bright, blue, meter_mean, range_mean


def sample(bright_prob, blue_prob, sign, error):
    """Seeded counts illustrate the sampling uncertainty of the two separate banks."""
    walk_seed, held_seed = SEED + sign, SEED + sign + 4
    rng_walk, rng_hold = Random(walk_seed), Random(held_seed)
    span = sum(abs(c) for c in WEIGHTS[1:])
    cumulative = list(accumulate(abs(c) for c in WEIGHTS[1:]))
    counts = [[0, 0] for _ in bright_prob]
    signed = 0
    for _ in range(SHOTS):
        i = bisect_right(cumulative, rng_walk.randrange(span))
        p = bright_prob[i]
        bright = rng_walk.randrange(p.denominator) < p.numerator
        counts[i][int(bright)] += 1
        signed += (1 if WEIGHTS[1 + i] > 0 else -1) * (1 if bright else -1)
    estimate = Fraction(WEIGHTS[0], SCALE) + Fraction(span * signed, SCALE * SHOTS)
    radius = span / SCALE * sqrt(2 * log(800) / SHOTS) + error / SCALE
    hist = draw_blue_histogram(blue_prob, rng_hold)
    hops = [min(b, probe.N - b) for b in range(probe.N)]
    held = sum(r * n for r, n in zip(hops, hist, strict=True)) / SHOTS
    # Four two-sided intervals, joint failure probability at most one percent.
    held_radius = 5 * sqrt(log(800) / (2 * SHOTS)) + 100 / SCALE
    def interval(x, half):
        return [floor((float(x) - half) * 10**8) / 10**8, ceil((float(x) + half) * 10**8) / 10**8]

    return dict(walk_seed=walk_seed, held_seed=held_seed, signed_meter_count=signed,
                dark_bright_counts_at_each_nonzero_depth=counts,
                inferred_hops=float(estimate), inferred_interval=interval(estimate, radius),
                held_blue_histogram=hist, held_hops=held, held_interval=interval(held, held_radius))


def report():
    twice = probe.twice_generator(probe.native_bonds())
    moments = walk_restrictions(twice)
    effects = energy.receiver_effects(twice)
    hops = [min(b, probe.N-b) for b in range(probe.N)]
    target, _ = energy.score(effects, hops)
    _, error = fixed_meter(moments, target)
    assert error <= 2
    single_range = sum(abs(c) for c in WEIGHTS[1:]) / SCALE
    n99 = ceil(2 * single_range**2 * log(200) / (0.01 - error / SCALE)**2)
    arms = []
    contrasts = []
    for sign in (1, -1):
        bright, blue, predicted, released = source_comparison(moments, effects, sign, error)
        contrasts.append((predicted, released))
        arms.append(dict(green_homes=[4, 6], relative_sign=sign, initial_mean_exchange="2",
                         predicted_mean_hops=round(float(predicted), 14),
                         ideal_range=round(float(released), 14),
                         **sample(bright, blue, sign, error)))
    # Opposite source signs at equal initial energy have distinct population
    # means. Both calculated contrasts exceed the certified operator uncertainty.
    for plus, minus in zip(*contrasts, strict=True):
        assert plus-minus > Fraction(2*error, SCALE)
    return dict(source=probe.input_record(), blue_launch=energy.BLUE_HOME, green_homes=list(energy.HOMES),
                target="mean blue hop distance from its launch owner after action four; real source density",
                path_count=10, allowed_depths=[0, MAX_DEPTH], used_depths=list(DEPTHS),
                weights_in_trillionths=list(WEIGHTS), uniform_error_picohops=error,
                nonconstant_weight_l1=single_range, copies_per_bank=SHOTS, seed=SEED,
                sampling_provenance={
                    "kind": "seeded simulated pointer counts",
                    "generator": "Python random.Random, integer randrange",
                    "programmed_walk_law": "exact rational Ramsey bright probabilities at eight randomized depths",
                    "held_law": "ten terminal blue probabilities rounded to one trillion integer tickets",
                    "copies_per_source_sign": {"walk": SHOTS, "held_blue": SHOTS},
                    "coverage": "four simultaneous two-sided Hoeffding intervals, at least 99 percent",
                    "single_forecast_design": "99 percent for one predicted population mean and half-width 0.01 hop",
                    "acceptance": "deterministic population comparisons and uniform operator error",
                },
                copies_for_99_percent_and_0_01_hop=n99, source_comparisons=arms)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = report()
    path = HERE / "walk_meter.json"
    if args.write:
        path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif output != json.loads(path.read_bytes()):
        raise SystemExit("Controlled walk forecast or counter records differ.")
    else:
        print("Verified the controlled-swap range forecast, signed-depth banks and held blue counts.")
