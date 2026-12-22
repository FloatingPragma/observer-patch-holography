"""Detector and control checks independent of the fitted chart."""

import numpy as np
import pytest

from . import transit


def test_peak_and_missing_next_report():
    x = 1000 - 100 * (np.arange(5) - 2.25) ** 2
    assert transit.mark(x[:3]) is None
    count, offset = transit.mark(x)
    assert count == 3
    assert offset == pytest.approx(0.25)
    assert transit.mark(x, 1024) is None
    with pytest.raises(ValueError):
        transit.mark([600, 700, np.nan])


def test_reads_without_chart_and_flags_wrong_launch():
    data = np.zeros((7, 3, 4))
    data[0, 0, 3] = 2**18
    data[2, 1, 1] = 2048
    data[5, 2, 1] = 1025
    # A larger later echo cannot displace a resolved first crest.
    data[5, 1, 1] = 4096
    times = transit.read_times(dict(rate=data), 0)
    assert times[1]["write"] == 3
    assert times[2]["age"] == 5.5
    assert times[1]["crest"] is None
    reversed_order = transit.read_times(dict(rate=data[:, [0, 2, 1]]), 0)
    assert times[1] == reversed_order[2]
    data[4, 2, 3] = 1
    with pytest.raises(ValueError, match="one positive launch"):
        transit.read_times(dict(rate=data), 0)


def test_order_excludes_equal_shells():
    theta = np.array([0.1, 0.1, 0.2, 0.6])
    marker = np.array([3.0, 3.0, 2.0, 4.0])
    near = transit.pair_order(theta, marker, 0)
    assert near["pairs"] == 5 and near["reversed"] == 2
    far = transit.pair_order(theta, marker, 0.15)
    assert far["pairs"] == 3 and far["reversed"] == 0
