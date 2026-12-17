"""Sign, price and zero-profile controls on the World release."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from . import uniform as u


def test_uniform_comparison():
    fresh = u.report()
    stored = json.loads(Path(u.__file__).with_suffix(".json").read_bytes())
    for key in fresh.keys() - {"N", "P"}:
        assert fresh[key] == stored[key]
    assert u.cost_error() < 0.000121 < u.cost_error(u.WIDTH // 2)
    for arm in ("N", "P"):
        a, b = fresh[arm], stored[arm]
        for key in ("sites", "shells", "action"):
            np.testing.assert_allclose(a[key], b[key], atol=3, rtol=0)
        for stop in ("0", "32", "64", "128"):
            np.testing.assert_allclose(
                a["no_delay"][stop], b["no_delay"][stop], atol=3, rtol=0
            )
        null = (arm == "P") / 9
        np.testing.assert_allclose(
            np.asarray(a["no_delay"]["0"]) / u.UNIT, null, atol=1e-8, rtol=0
        )
        split, coherent, mixed = np.asarray(a["sites"]) / u.UNIT
        np.testing.assert_allclose(mixed, null, atol=1e-8, rtol=0)
        if arm == "N":
            sign = np.where(abs(np.arange(9) - 4) <= 2, 1, -1)
            assert min(split * sign) > 0.0025
            assert coherent[4] < -0.007 and min(coherent[[0, 8]]) > 0.02
            # Every strictly increasing radial weight gives a negative moment.
            assert min(np.cumsum(np.asarray(a["shells"][0]) / u.UNIT)[:-1]) > 0.012
        else:
            assert min(split) > 0.081
    delta = (np.array(fresh["N"]["action"]) - fresh["P"]["action"]) / u.UNIT
    assert delta[0] < -0.36
    assert min(delta[0] - delta[1:]) > 0.19


def test_equal_colour_and_unread_controls():
    g = u.profile.source.guide(False)
    # All ten two-triple partitions with the first positive in triple one.
    assert len(list(combinations(range(1, 6), 2))) == 10
    d = u.profile.source.determinants(g)
    np.testing.assert_allclose(d @ d.T, 2 * np.eye(5), rtol=0, atol=1e-12)
    for label in (4, 5):
        keep = g.data[0][:, 9] == label
        sel = np.repeat(keep, 5)
        hit = u.split_cost.equal(g, 0)[sel][:, sel]
        x = u.split_cost.split(g, label)[sel]
        assert np.linalg.norm((hit @ x).data) < 1e-12
        assert abs(hit.diagonal().mean() - 1 / 12) < 1e-12
        # Every visit followed by an unread layout leaves the uniform law.
        # Partial trace over output colours must be scalar on each input block.
        for layer in u.split_cost.LAYERS:
            gate = g.layer(layer)[sel][:, sel].tocoo()
            keys = (gate.row // 5) * 252 + gate.col // 5
            key, pos = np.unique(keys, return_inverse=True)
            blocks = np.zeros((len(key), 5, 5), complex)
            blocks[pos.ravel(), gate.row % 5, gate.col % 5] = gate.data
            gram = blocks.conj().transpose(0, 2, 1) @ blocks
            p = gram[:, 0, 0].real
            np.testing.assert_allclose(
                gram, p[:, None, None] * np.eye(5), rtol=0, atol=1e-12
            )
            for indices in (key // 252, key % 252):
                np.testing.assert_allclose(
                    np.bincount(indices, weights=p), np.ones(252), rtol=0, atol=1e-12
                )
