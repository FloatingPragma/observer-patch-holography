from itertools import product

import numpy as np
from scipy.stats import binom

from . import read, run


def test_reversal_on_both_orientations():
    data = read.records()
    assert [tuple(row["setting"]) for row in data] == list(
        product(range(2), range(3), range(2))
    )
    bands = read.ratios(data, run.STOPS)
    assert bands[0, :, 0, 1].max() < 3.00007 < 3.00153 < bands[1, :, 0, 0].min()
    assert bands[0, :, 1, 0].min() > 3.16703 > 3.16564 > bands[1, :, 1, 1].max()


def test_both_interference_outputs():
    """The reference is stationary globally. Local projections have extra weight."""
    for row in read.records():
        background, mode, _ = row["setting"]
        assert len(row["repairs"]) == 10
        p = np.exp((np.sqrt(5) - 3) / 32 - (2, 16)[background] / 64)
        theta = 0 if mode == 1 else p / 2
        u = p * p * np.sinc(theta / np.pi) / 3
        b = np.sin(theta / 2) ** 2
        alpha = run.ANGLES[background] if mode else 0
        omega = np.arccos(np.cos(theta) - 2 * u * (1 - np.cos(alpha)))
        intervals = read.invert(row["reports"], run.STOPS)
        assert any(lo <= omega <= hi for lo, hi in intervals)
        assert len(intervals) == 1
        counts = np.array(row["reports"]).sum(axis=0)
        assert np.all(counts.sum(axis=1) == run.SHOTS)
        x = omega * np.array(run.STOPS)
        extra = 4 * u * b / (u + b) * (np.sin(x) / np.sin(omega)) ** 2
        for sign, hits in zip((1, -1), counts.T[:2], strict=True):
            prob = ((np.cos(x) + sign) ** 2 + extra) / 4
            assert np.all(binom.cdf(hits, run.SHOTS, prob) >= read.TAIL)
            assert np.all(binom.sf(hits - 1, run.SHOTS, prob) >= read.TAIL)
        if mode == 0:
            # At the first paid stop the isolated-global-mode answer fails.
            naive = (np.cos(omega) - 1) ** 2 / 4
            assert binom.sf(counts[1, 1] - 1, run.SHOTS, naive) < read.TAIL


def test_do_not_collapse_aliases():
    result = read.invert([[[32768, 0, 0]]], [4])
    assert len(result) == 3
    for target, (lo, hi) in zip((0, np.pi / 2, np.pi), result, strict=True):
        assert lo <= target <= hi
