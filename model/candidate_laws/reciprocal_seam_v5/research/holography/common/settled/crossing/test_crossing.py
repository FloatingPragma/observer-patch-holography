"""View tests, pulse replay, mark controls and the two-reader rejection."""

import json
from itertools import pairwise

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.crossing import (
    bounds,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.crossing import (
    pulse as p,
)


def test_archive_and_held_terminal():
    words, links, reg = p.read()
    assert reg["guide_minus_launch_versions"] == [-2, -2, -2, -2, 2, 2, 2]
    assert len(reg["guide_minus_launch_in_28_views"]) == 28
    assert words[756] == 6
    assert (779, 778) not in links
    assert words[568] == words[757] == 4
    for road in p.ROADS.values():
        assert not set(road[1:]).intersection(p.CABD)
        assert all(links[x, y][1] == -links[y, x][1] for x, y in pairwise(road))


def test_replay():
    assert p.render() == (p.HERE / "signals.json").read_text()


def test_enclosures():
    bounds.verify()


def test_earliest_and_blind_control():
    data = json.loads((p.HERE / "signals.json").read_text())
    for name, expected in (("C", [2, 3, 3]), ("D", [3, 3, 2])):
        road = data[name]
        assert road["source_first"] == expected
        assert road["guide_first"] == 3
        z = np.array(road["terminal_readings"])
        for k, n in enumerate(expected):
            delta = z[:, 1, k, :, 0] - z[:, 0, k, :, 0]
            assert abs(delta[:, : n - 1]).max() < 1e-9
            assert abs(np.ptp(delta[:, :, 1], axis=0)).max() < 1e-9
        actual = np.array(road["guide_natural_slope"])
        assert actual[2, 1, 1] == 0 and actual[2, 1, 0] != 0
    assert np.array(data["control"]["neutral_switch_slope"])[2, 0].min() > 0.06


def test_centroid_gain_and_direction():
    data = json.loads((p.HERE / "signals.json").read_text())
    target = np.array([2 / 3, 0, -2 / 3])
    for size in (2, 3):
        columns = []
        for key in ("C", "D"):
            panel = data[key]
            response = np.array(panel["source_probe_arms"])
            slopes = []
            for k, n in enumerate(panel["source_first"]):
                pair = response[:, k, :, 0]
                expected = panel["windows_mean_and_slope"][str(size)][k]
                assert np.allclose(
                    p.shape(7 * pair, n, size), expected, rtol=0, atol=2e-9
                )
                slopes.append(expected[1])
            columns.append(slopes)
        normal = np.cross(*columns)
        err = abs(normal @ target) / np.linalg.norm(normal, ord=1)
        assert err > 0.36
        residual = np.sign(normal) * np.sign(normal @ target) * err
        fit = np.stack(columns).T
        coeff = np.linalg.lstsq(fit, target - residual, rcond=None)[0]
        assert np.max(abs(fit @ coeff - target)) <= err + 1e-11
