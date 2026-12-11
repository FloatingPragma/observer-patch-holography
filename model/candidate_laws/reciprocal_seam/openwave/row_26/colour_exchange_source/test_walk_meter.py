from fractions import Fraction
from itertools import permutations
import json
from math import ceil, floor, log, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import walk_meter as meter


def test_coherent_coin_and_ramsey_pointer_against_each_recurrence():
    receipt = json.loads((meter.HERE / "walk_meter.json").read_bytes())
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
    predicted = {1: Fraction(), -1: Fraction()}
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
                c = meter.WEIGHTS[meter.DEPTHS.index(n)]
                predicted[sign] += Fraction(c, meter.SCALE)*(bright-dark)
        if n < 48:
            selected = np.stack([arm[image] for arm, image in zip(arms, swaps, strict=True)])
            arms = selected.sum(axis=0) - 5 * selected
    for arm in receipt["source_comparisons"]:
        assert abs(float(predicted[arm["relative_sign"]]) - arm["predicted_mean_hops"]) < 1e-14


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
    assert [arm["relative_sign"] for arm in receipt["source_comparisons"]] == [1, -1]
    assert len(set(receipt["used_depths"])) == len(receipt["used_depths"]) == 9
    assert receipt["used_depths"] == list(meter.DEPTHS)
    span = Fraction(sum(abs(c) for c in meter.WEIGHTS[1:]), meter.SCALE)
    assert float(span) == receipt["nonconstant_weight_l1"]
    seeds = set()
    for arm in receipt["source_comparisons"]:
        sign = arm["relative_sign"]
        seeds.update((arm["walk_seed"], arm["held_seed"]))
        v = np.array([int(w.index(3) == 0) * (int(w.index(2) == 4) + sign*int(w.index(2) == 6))
                      for w in words]) / sqrt(2)
        mean = (abs(u @ v)**2) @ ranges
        assert abs(arm["ideal_range"] - mean) < 3e-14
        assert abs(arm["predicted_mean_hops"] - mean) < receipt["uniform_error_picohops"]/meter.SCALE
        s = 0
        counts = arm["dark_bright_counts_at_each_nonzero_depth"]
        assert sum(dark+bright for dark, bright in counts) == meter.SHOTS
        for c, (dark, bright) in zip(meter.WEIGHTS[1:], counts, strict=True):
            assert dark >= 0 and bright >= 0
            s += (bright - dark) * (1 if c > 0 else -1)
        assert s == arm["signed_meter_count"]
        estimate = Fraction(meter.WEIGHTS[0], meter.SCALE) + span*s/meter.SHOTS
        assert float(estimate) == arm["inferred_hops"]
        hist = arm["held_blue_histogram"]
        assert len(hist) == 10 and min(hist) >= 0 and sum(hist) == meter.SHOTS
        held = Fraction(sum(min(b, 10-b)*count for b, count in enumerate(hist)), meter.SHOTS)
        assert float(held) == arm["held_hops"]
        for result, radius, interval in [
            (estimate, float(span)*sqrt(2*log(800)/meter.SHOTS)
             + receipt["uniform_error_picohops"]/meter.SCALE, arm["inferred_interval"]),
            (held, 5*sqrt(log(800)/(2*meter.SHOTS)) + 100/meter.SCALE, arm["held_interval"]),
        ]:
            assert interval == [floor((float(result)-radius)*1e8)/1e8,
                                ceil((float(result)+radius)*1e8)/1e8]
    assert len(seeds) == 4
    assert receipt["uniform_error_picohops"] <= 2
    assert receipt["copies_for_99_percent_and_0_01_hop"] == 112386


def test_population_prediction_survives_an_unresolved_count_illustration(monkeypatch):
    baseline = json.loads((meter.HERE / "walk_meter.json").read_bytes())
    monkeypatch.setattr(meter, "SHOTS", 1)
    sample = meter.report()
    for arm, expected in zip(sample["source_comparisons"], baseline["source_comparisons"], strict=True):
        assert arm["predicted_mean_hops"] == expected["predicted_mean_hops"]
        assert arm["ideal_range"] == expected["ideal_range"]
        assert sum(arm["held_blue_histogram"]) == 1
    plus, minus = [row["inferred_interval"] for row in sample["source_comparisons"]]
    assert max(plus[0], minus[0]) <= min(plus[1], minus[1])
