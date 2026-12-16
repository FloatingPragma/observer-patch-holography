"""Independent sharp contact and monitored controls for the eleven homes."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import rail_tag as r


def test_sector_identity_and_cyclic_overlap():
    data = json.loads(r.OUT.read_text())
    s, order = r.guide(1)
    ids, _ = r.inputs()
    assert len(s.layers) == 5
    assert tuple(s.exterior) == tuple(int(i == ids[0]) for i in s.owners)
    depths = np.array([0, 1, 2, 3, 4, 5, 6, 2, 3, 5, 6])
    np.testing.assert_allclose(s.electric[order], depths / 108, atol=1e-15, rtol=0)
    layers = []
    for group in s.layers:
        H = np.diag(depths / 108)
        for k in group:
            i, j = (ids.index(x) for x in s.edges[k])
            v = np.eye(11)[i] - np.eye(11)[j]
            H += pi / 4 * np.outer(v, v)
        for tag in (1, 2, 3):
            t, ix = r.guide(tag)
            np.testing.assert_allclose(
                t._generator(group)[np.ix_(ix, ix)], H, rtol=0, atol=1e-14
            )
        layers.append(expm(-1j * H))
    expected = (1 - data["hop"]) ** 0.5
    for j in [0, 7]:
        z = np.eye(11)[j]
        for tick in range(17):
            w = z
            for k in range(tick, tick + 5):
                w = layers[k % 5] @ w
            assert abs(abs(np.vdot(z, w)) - expected) < 1e-13
            assert max(abs(z) ** 2 + abs(w) ** 2) < 2 - data["away_sum"] + 1e-13
            assert (
                sum(abs(z[ids.index(i)] - z[ids.index(j)]) ** 2 / 2 for i, j in s.edges)
                > data["odd_sum_floor"]
            )
            z = layers[tick % 5] @ z


def test_both_launch_sites_and_phase_control():
    data = json.loads(r.OUT.read_text())
    sample = data["sample"]
    replay = r.report(sample)
    for key in ("hop", "away_sum", "odd_sum_floor", "simultaneous_error"):
        assert abs(data[key] - replay[key]) < 1e-14
    assert replay["odd_sum_floor"] > 0.03924 and replay["away_sum"] > 0.29289
    assert data["inputs"] == r.PINS and data["rail_tags_sha256"] == r.TAGS
    assert replay["panel_gaps"] == data["panel_gaps"] == [1372, 2057]
    assert data["schedule"] == replay["schedule"]
    for name in "GJ":
        np.testing.assert_allclose(
            data["J_free_marked"][name],
            replay["J_free_marked"][name],
            atol=2e-12,
            rtol=0,
        )
    N = sample["shots"]
    assert N == 2**22
    seen = set()
    for launch, marked, tag, flip, hits, passes in sample["rows"]:
        assert (
            abs(hits / N - replay["J_free_marked"][launch][marked])
            < replay["simultaneous_error"]
        )
        assert passes == (0 if flip else N)
        assert not flip or tag == "12+"
        seen.add((launch, marked, tag, flip))
    assert len(seen) == 24 and replay["simultaneous_error"] < 0.00117
    # A supplied terminal phase on the transported tag leaves both
    # electric reports invariant. It reverses this local test exactly.
    s, ix = r.guide(1)
    y = s.evolve(15)[ix]
    tag = np.array([1, 1, 0]) / np.sqrt(2)
    for flip in (False, True):
        z = y[:, None] * tag * [1, -1 if flip else 1, 1]
        np.testing.assert_allclose(
            np.sum(abs(z) ** 2, axis=1), abs(y) ** 2, atol=1e-14, rtol=0
        )
        assert abs(np.linalg.norm(z @ tag) ** 2 - int(not flip)) < 1e-13
