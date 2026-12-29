"""One fixed spin rotation cannot preserve the two revealed reset directions."""

import json
from math import log, sqrt
from pathlib import Path

import pytest

from ..janus import network
from . import menu, reversal, six, tag
from .exact import Q, ROOT


def test_record_bounds():
    g = ROOT/5
    s, v = (1+g)/2, (1-g)/2
    assert 1-g*g == Q(4)/5
    # Only the two vertices of this edge can saturate the pooled score.
    for i in network.ports:
        x = (menu.dot(i, 4)+menu.dot(i, 5))/2
        assert x <= s and (x == s) == (i in (4, 5))
    for d in (-1, 1):
        for j in network.ports:
            for word in ((), (0, 1), (1, 0)):
                a, b = [d*six.contrast(network.pole(k, d), j, word) for k in (4, 5)]
                # Private mixing is stationary for all twelve questions.
                assert a+b == menu.dot(4, j)+menu.dot(5, j)
                if j in (4, 5):
                    diff = v if not word else -3*v/5
                    assert (a, b) == ((s+diff, s-diff) if j == 4 else (s-diff, s+diff))


def test_invalid_tag():
    with pytest.raises(ValueError, match="Unknown reset"):
        reversal.settle(0, 1, 0, probe=False, tagged="hidden")
    with pytest.raises(ValueError, match="ordinary calibration"):
        reversal.settle(0, 1, 0, probe=True, tagged="private")


def interval(counts, expected, factor=1600):
    low, high = counts
    n = low+high
    r = sqrt(2*log(factor)/n)
    mean = (high-low)/n
    assert abs(mean-expected) <= r
    return max(-1, mean-r), min(1, mean+r)


@pytest.mark.parametrize("level", [0, 1])
def test_conditional_preparations(level):
    receipt = json.loads(Path(__file__).with_name("tag.json").read_text(encoding="utf-8"))
    assert len(receipt) == 6
    g = 1/sqrt(5)
    s, v = (1+g)/2, (1-g)/2
    match = []
    for arm, name in enumerate((None, "recorded", "private")):
        row = tag.collect(level, name)
        assert row == receipt[2*arm+level]
        signs = row["signs"]
        if not arm:
            for offset in (0, 4):
                cells = signs[offset:offset+4]
                assert cells[0][0] == cells[3][0] == 0
                a, b, c, e = [interval(cell, value)
                              for cell, value in zip(cells, (1, g, g, 1), strict=True)]
                assert min(a[0], b[0], c[0], e[0]) > 0
                assert a[0]*e[0] > b[1]*c[1]
            continue
        for i, diff in enumerate((v, -3*v/5) if arm == 1 else (0, 0)):
            same, other = signs[2*i:2*i+2]
            match.append(interval(same, s+diff))
            interval(other, s-diff)
            interval(tuple(map(sum, zip(same, other))), s)
        if arm == 1:
            assert signs[0][0] == 0
    if level:
        assert match[1][1] < min(match[0][0], match[3][0])
