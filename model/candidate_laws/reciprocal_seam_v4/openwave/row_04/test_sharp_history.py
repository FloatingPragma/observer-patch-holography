"""Check the two-record probabilities and the disturbance bound independently."""

from itertools import combinations, permutations
import json
from math import prod
from pathlib import Path

import numpy as np

from ...runner import check
from . import sharp_history as h

RECORD = json.loads(Path(h.__file__).with_suffix(".json").read_text())


def test_every_launch():
    check(h.read(), RECORD)
    results = RECORD["histories"]
    a = np.array(results["registered"]["twice"])
    b = np.array(results["independent_upper"]["twice"])
    assert min(a) > 0.00505 and max(a) < 0.00952
    assert min(a / b) > 35.9
    assert min(results["registered"]["once"]) > 0.0524
    assert max(results["with_calibration_error"]["once"]) < 0.021
    assert max(results["with_calibration_error"]["twice"]) < 0.000241
    assert max(results["changed_phase"]["twice"]) < 5e-6
    assert max(results["random_swap"]["twice"]) < 9e-7
    assert min(RECORD["both_moves_then_within_six"]) > 0.000438


def test_single_observer_bound():
    # Reconstruct the envelope from one-body readings in the physical order.
    total = np.eye(48, dtype=complex)
    for layer in RECORD["layers"]:
        move = np.eye(48, dtype=complex)
        for i in layer:
            move[i : i + 2, i : i + 2] = np.array([[1, 1j], [1j, 1]]) / (1 + 1j)
        total = move @ total
    seen = abs(np.linalg.matrix_power(total, 100)) ** 2
    for key, err in [("independent_upper", 0), ("with_calibration_error", 0.001)]:
        step = np.zeros((46, 46))
        for i, j in np.ndindex(step.shape):
            if abs(i - j) >= 12:
                step[i, j] = (
                    sum(
                        prod(
                            np.sqrt(seen[i + k, j + source] + err)
                            for k, source in enumerate(order)
                        )
                        for order in permutations(range(3))
                    )
                    ** 2
                )
        a = RECORD["histories"][key]
        np.testing.assert_allclose(step.sum(0), a["once"], atol=1e-13, rtol=0)
        np.testing.assert_allclose((step @ step).sum(0), a["twice"], atol=1e-13, rtol=0)


def test_direct_contact_controls():
    # Lexicographic triples. Apply each contact on the three different dynamics.
    triples = list(combinations(range(48), 3))
    rank = {q: i for i, q in enumerate(triples)}
    ops = []
    for layer in RECORD["layers"]:
        for k in layer:
            a = [i for i, x in enumerate(triples) if k in x and k + 1 not in x]
            b = [rank[tuple(k + 1 if j == k else j for j in triples[i])] for i in a]
            c = [i for i, x in enumerate(triples) if k in x and k + 1 in x]
            ops.append((np.array(a), np.array(b), np.array(c)))
    starts = [0, 4, 22, 45]
    line = [rank[i, i + 1, i + 2] for i in range(46)]
    amp = np.zeros((len(triples), len(starts), 3), complex)
    amp[np.array(line)[starts], np.arange(len(starts)), :] = 1
    mid = np.array([0.5 - 0.5j, 0.5 - 0.5j, 0.5])
    for _ in range(100):
        for a, b, c in ops:
            left, right = amp[a], amp[b]
            amp[a] = mid * left + (1 - mid) * right
            amp[b] = mid * right + (1 - mid) * left
            amp[c, :, 1] *= -1j
    for col, name in enumerate(("registered", "changed_phase", "random_swap")):
        prob = amp[line, :, col].real if col == 2 else abs(amp[line, :, col]) ** 2
        mask = abs(np.arange(46)[:, None] - starts) >= 12
        recorded = np.array(RECORD["histories"][name]["once"])[starts]
        np.testing.assert_allclose((prob * mask).sum(0), recorded, atol=2e-13, rtol=0)


def test_disturbance():
    bounds = RECORD["bound"]
    for width, row in bounds["widths"].items():
        b = max(row["tail_square_by_offset"])
        for name, positions in [
            ("all_positions", slice(None)),
            ("interior", slice(3, -3)),
        ]:
            w = min(bounds["min_weight_by_position"][positions])
            for count, lower in row[name].items():
                d = np.sqrt(int(count) * b)
                if lower > 0:
                    assert (
                        abs(np.sqrt(lower) + d * np.sqrt(1 - lower) - np.sqrt(w))
                        < 1e-12
                    )
                else:
                    assert d >= np.sqrt(w)
        if width == "10":
            assert row["all_positions"]["100"] > 0.00786
            assert row["interior"]["100"] > 0.1010
