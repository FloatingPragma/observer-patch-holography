"""Check contraction, matching coverage and the critical lag on the inferred chart."""
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import pytest

from . import reader, simultaneous


def test_spectral():
    chart = json.loads(Path(__file__).with_name("results.jsonl").read_text().splitlines()[1])["chart"]
    assert simultaneous.forced(chart) == {9: 12, 10: 2}
    assert not simultaneous.spectral(chart, F(939, 1000))
    p = np.zeros((80, 80))
    p[np.arange(80)[:, None], chart] = 1/3
    # Independent floating check. The proof uses the exact leading minors.
    magnitude = max(abs(np.linalg.eigvalsh(p-1/80)))
    assert np.cos(np.pi/8) < .939 < magnitude < .9395 < np.cos(np.pi/9)
    for lag in (9, 10):
        far = [set().union(*row[lag+1:]) for row in reader.first_arrivals(chart)]
        permutations = simultaneous.matchings(far)
        assert sorted(pair for group in permutations for pair in group) == sorted(
            (i, j) for i, row in enumerate(far) for j in row)
        for group in permutations:
            for column in zip(*group):
                assert sorted(column) == list(range(80))


def test_false_certificates():
    with pytest.raises(ValueError):
        simultaneous.matchings([{1}, {1}])
    assert not simultaneous.positive([[1, 0], [0, 0]])
    assert not simultaneous.positive([[1, 2], [2, 1]])
    assert not simultaneous.spectral([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]], F(1, 3))
