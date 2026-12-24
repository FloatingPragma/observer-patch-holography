"""Check the joint event probabilities and retain both matrix tests."""

from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import play
from . import pairs
from .test_service import paths


def test_joint_event_on_each_preparation():
    for i, j in product(range(3), repeat=2):
        tips, script = pairs.settings(i, j)
        weights = dict(paths(tips, play.register(tips, script)))
        assert sum(weights.values()) == 1
        for a, b in product((-1, 1), repeat=2):
            assert sum(p for word, p in weights.items() if word[:2] == (a, b)) == Q(
                1, 4
            )
            assert weights.get((a, b, -1, -1), 0) == Q(1 - a * b * (i == j), 16)


def test_all_pair_intervals_exclude_singular_forms():
    reports = json.loads(pairs.FILE.read_text())
    assert set(reports) == {"20", "80"}
    radius = sqrt(32 * log(6400) / pairs.N)
    for size, report in reports.items():
        counts = report["counts"]
        assert len(counts) == 9
        assert all(
            len(row) == 16 and min(row) >= 0 and sum(row) == pairs.N for row in counts
        )
        matrix = pairs.matrix(counts)
        for i, j in product(range(4), repeat=2):
            target = (1 if i == 0 else -1) if i == j else 0
            assert abs(matrix[i][j] - target) <= radius
        sym = [
            [(v + matrix[j][i]) / 2 for j, v in enumerate(row)]
            for i, row in enumerate(matrix)
        ]
        assert pairs.margin(matrix) > 0
        assert pairs.margin(sym) > 0
        assert (round(pairs.margin(matrix), 4), round(pairs.margin(sym), 4)) == {
            "20": (0.1891, 0.2274),
            "80": (0.1613, 0.2208),
        }[size]
