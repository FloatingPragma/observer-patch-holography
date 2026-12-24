"""Direct histories, held comparisons and the two independent range calculations."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import pytest

from . import blind_ranges, ranging, rings, survey, range_aliases
from .survey_panel import rank


def receipt(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def test_range_replay():
    got = survey.collect()
    assert got == receipt("survey")
    for run in got["runs"][:2]:
        score = run["scores"]
        assert score["positions"] == score["accepted"] == score["in_band"] == 72
        assert score["reserved"] == score["predicted"] == 36
        assert run["blank_accept"] == 0
        assert not score["early_accept"] and not score["shifted_accept"]
        d = np.array([row[:7] for row in run["squared"]])
        assert (d == d.T).all()
        assert rank(d[0, :] + d[:, 0:1] - d) == 2
        # The three opposite stations and the other three all contribute.
        assert sorted(d[1]) == [0, 9, 9, 9, 27, 27, 36]
    assert got["runs"][2]["scores"]["accepted"] == 0


def test_tail_inversion():
    assert ranging.read([0] * 20) is None
    assert ranging.parse(30, 119) is None
    assert ranging.parse(31, 118) is None
    for n in range(1, 21):
        for a in range(1 + n // 2):
            u, v = ranging.ratios(a, n - a)
            assert ranging.parse(u, v).squared == n * n - a * (n - a)
    for r, curve in blind_ranges.responses().items():
        if r >= 7:
            t = next(i for i, v in enumerate(curve) if v)
            u, v = (Q(curve[t + k], curve[t]) for k in (1, 2))
            assert ranging.parse(u, v) == (t // 2 + 3, r, (u, v))
    anchors = [
        {0: 0, 1: 9, 2: 9, 3: 9},
        {0: 9, 1: 0, 2: 9, 3: 27},
        {0: 9, 1: 9, 2: 0, 3: 9},
    ]
    ranging.positions(anchors)
    anchors[2][3] += 1
    with pytest.raises(ValueError, match="residual"):
        ranging.positions(anchors)


def test_anonymous_ranges():
    data = blind_ranges.collect()
    assert data == receipt("blind_ranges")
    s = data["scores"]
    assert s["seen"] == s["seen_right"] == s["matched"] == 270
    assert s["missing"] == s["missing_right"] == s["decline"] == 72
    assert s["self"] == s["self_right"] == 19
    assert s["ties"] == 0 and data["registrations"] == 1
    assert not data["collisions"]["7"] and len(data["collisions"]["19"]) == 4
    rows = receipt("rings")["ranges"]
    full, _ = blind_ranges.reconstruct(rows)
    assert rank(full[:, 0:1] + full[0, :] - full) == 2
    for i, row in enumerate(rows):
        for j, r in enumerate(row):
            assert (r == full[i, j]) if r is not None else (full[i, j] in (0, 1, 3, 4))
    rows[1][2] = 1234
    with pytest.raises(ValueError, match="Nonreciprocal"):
        blind_ranges.reconstruct(rows)
    rows[2][1] = 1234
    with pytest.raises(ValueError):
        blind_ranges.reconstruct(rows)


def test_nineteen_sources():
    data = rings.collect()
    assert data == receipt("rings")
    assert data["ranks"]["1"] == {"7": 6}
    assert data["ranks"]["2"] == {"14": 15}
    assert data["ranks"]["3"] == {"19": 20}
    assert data["scores"]["reserved"] == dict(
        fits=42, binary=42, correct=42, transfer=42
    )
    assert not data["scores"]["controls"]["fits"]
    assert data["aliases"] == {"4027-3899": 1, "4019-3891": 1}


def test_listener_ambiguities():
    data = range_aliases.collect()
    assert data == receipt("range_aliases")
    assert len(data["records"]) == 4
    for pair in data["records"].values():
        assert all(
            m["even_lane"] and m["odd_lane"] and m["full_even_sum"] for m in pair
        )
