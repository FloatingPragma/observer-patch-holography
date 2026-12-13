"""Check first-sweep aperture and distribution bounds independently."""

from collections import defaultdict
from itertools import product
from pathlib import Path
import json

import numpy as np

from ...dynamics import Sector
from ...runner import check
from . import binding


def test_coherent_full_sector():
    # Keep superpositions of lower locations. No in-flight load measurements.
    s = Sector(
        [(j, j + 1) for j in (0, 2, 4, 1, 3)],
        dict(enumerate([0, 1, 5, 1, 1, 0])),
        (0, -2, 0, 1, -1),
    )
    assert s.exterior == (0,) * 6
    layers = [[s.edges[k][0] for k in layer] for layer in s.layers]
    expected, _, tv = binding.bounds(layers, range(1, 5), 4, 0.499)
    for phase in [1, -1, 1j]:
        v = s.launch()
        v[s.words.index((0, 1, 1, 5, 1, 0))] = phase
        v /= np.sqrt(2)
        actual = s.evolve(len(s.layers), v)
        fair = v.copy()
        for swap in s.swaps:
            fair = (fair + 1j * fair[swap]) / np.sqrt(2)
        reports = defaultdict(lambda: np.zeros(2))
        for word, p, q in zip(s.words, abs(actual) ** 2, abs(fair) ** 2, strict=True):
            seats = tuple(i for i, label in enumerate(word) if label)
            reports[seats] += (p, q)
        assert sum(abs(p - q) for p, q in reports.values()) / 2 <= float(tv) + 1e-13
        rows = np.array(
            [
                sum(
                    (x for seats, x in reports.items() if seats[-1] - seats[0] < size),
                    start=np.zeros(2),
                )
                for size in range(4, 9)
            ]
        )
        assert np.all(expected[0] <= rows[:, 0] + 1e-13)
        assert np.all(rows[:, 0] <= expected[2] + 1e-13)
        np.testing.assert_allclose(rows[:, 1], expected[1], atol=1e-13, rtol=0)


def test_distance_against_all_leaf_events():
    tree = (None, ((None, None), None))
    optimum = 0
    for a, b, c in product([0.497, 0.5], repeat=3):
        law = np.array([1 - a, a * (1 - b) * (1 - c), a * (1 - b) * c, a * b])
        difference = law - [0.5, 0.125, 0.125, 0.25]
        for event in product([0, 1], repeat=4):
            optimum = max(optimum, difference @ event)
    assert abs(optimum - float(binding.distance(tree, 497))) < 1e-13


def test_replay():
    record = binding.read()
    check(record, json.loads(Path(binding.__file__).with_suffix(".json").read_bytes()))
    assert len(record["layers"]) == 7 and len(record["sites"]) == 457
    quartet, ten, nine = record["comparisons"]
    assert quartet["worst_upper"][1] < 0.783
    assert ten["worst_upper"][0] <= 0.503 and nine["worst_upper"][0] == 1
    assert nine["average"][2][0] < 0.63 and nine["average"][0][1] > 0.95
    assert nine["all_load_events_tv_decimal"] < 0.005621
