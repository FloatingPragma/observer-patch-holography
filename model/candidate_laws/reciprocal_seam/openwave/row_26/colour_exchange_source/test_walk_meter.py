from fractions import Fraction
from itertools import permutations
import json
from math import sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import walk_meter as meter


def test_coherent_coin_and_ramsey_pointer_against_each_recurrence():
    pairs = list(permutations(range(10), 2))
    home = [pairs.index((g, 0)) for g in (3, 4, 5, 6, 7)]
    swaps = []
    for path in range(10):
        other = (path + 1) % 10
        move = {path: other, other: path}
        swaps.append([pairs.index((move.get(g, g), move.get(b, b))) for g, b in pairs])
    k = sum(np.eye(90, dtype=int) - np.eye(90, dtype=int)[s] for s in swaps)
    moments = meter.walk_restrictions(k)
    # The unnormalized integer tensor starts with all ten paths equal.
    # After an iteration, divide by 5^n sqrt(10) to obtain the unitary walk.
    v = np.eye(90, dtype=int)[:, home].astype(object)
    arms = np.stack([v] * 10)
    incoming = arms.copy()
    for n in range(49):
        projected = arms.sum(axis=0)[home].tolist()
        assert meter.sp.Matrix(projected) / (10 * 5**n) == moments[n]
        if n in meter.DEPTHS:
            # Square the two Ramsey amplitudes after adding a bypass to the
            # complete path + tag tensor. Keep all residual path components.
            for sign in (-1, 1):
                bypass = (incoming[:, :, 1] + sign * incoming[:, :, 3]) * 5**n
                walk = arms[:, :, 1] + sign * arms[:, :, 3]
                norm = 80 * 5**(2*n)  # includes the two-word source and the beamsplitters
                bright = Fraction(int(np.sum((bypass + walk)**2)), norm)
                dark = Fraction(int(np.sum((bypass - walk)**2)), norm)
                assert bright + dark == 1
                source = meter.sp.Matrix([0, 1, 0, sign, 0])
                assert bright - dark == Fraction((source.T * moments[n] * source)[0] / 2)
        if n < 48:
            selected = np.stack([arm[image] for arm, image in zip(arms, swaps, strict=True)])
            arms = selected.sum(axis=0) - 5 * selected


def test_held_blue_target_and_count_reconstruction():
    receipt = json.loads((meter.HERE / "walk_meter.json").read_bytes())
    # Independent release built in the physical stock-word basis, then trace green.
    words = []
    for g, b in permutations(range(10), 2):
        word = [1] * 10
        word[g], word[b] = 2, 3
        words.append(tuple(word))
    h = np.zeros((90, 90))
    for j, word in enumerate(words):
        for a in range(10):
            b = (a + 1) % 10
            swapped = list(word)
            swapped[a], swapped[b] = swapped[b], swapped[a]
            h[j, j] += .5
            h[words.index(tuple(swapped)), j] -= .5
    u = expm(-4j*h)
    ranges = np.array([min(w.index(3), 10-w.index(3)) for w in words])
    for arm in receipt["source_comparisons"]:
        sign = arm["relative_sign"]
        v = np.array([int(w.index(3) == 0) * (int(w.index(2) == 4) + sign*int(w.index(2) == 6))
                      for w in words]) / sqrt(2)
        mean = (abs(u @ v)**2) @ ranges
        assert abs(arm["ideal_range"] - mean) < 1e-11
        s = 0
        for c, (dark, bright) in zip(meter.WEIGHTS[1:], arm["dark_bright_counts_at_each_nonzero_depth"], strict=True):
            s += (bright - dark) * (1 if c > 0 else -1)
        estimate = meter.WEIGHTS[0] / meter.SCALE + receipt["nonconstant_weight_l1"] * s / meter.SHOTS
        assert abs(estimate - arm["inferred_hops"]) < 1e-14
        assert arm["inferred_interval"][0] < mean < arm["inferred_interval"][1]
        assert arm["held_interval"][0] < mean < arm["held_interval"][1]
    assert receipt["uniform_error_picohops"] <= 2
    assert receipt["copies_for_99_percent_and_0_01_hop"] == 112386
