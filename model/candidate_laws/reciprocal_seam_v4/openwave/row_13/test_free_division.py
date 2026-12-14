"""Cross-check both survival tests on the uncompressed mobile release."""

from fractions import Fraction as R
import json

import numpy as np

from . import free_division as d


def test_full_certificate_and_random_stop():
    out = json.loads(d.OUT.read_bytes())
    assert d.run() == out
    for side in "NP":
        record = out[side]
        assert min(map(R, record["gap_loss_by_rank"])) / (4 * 6) > R(1, 400)
        assert R(record["division_loss"]) / (4 * 17) > R(1, 15000)
        assert record["control"]["misses"][:5] == [0] * 5
        assert 125000000 < record["control"]["misses"][5] < 126000000


def test_observer_masks_and_full_propagation():
    for side in "NP":
        g, cols = d.f.panel(side)
        groups = d.masks(g.data[0])
        _, _, tail, triples = d.f.cuts.masks(g.data[0])
        assert np.array_equal(groups[0] | groups[2], np.repeat(tail, 5))
        assert np.array_equal(groups[1], np.repeat(triples, 5))
        assert cols[~np.logical_or.reduce(groups), :1440].nnz == 0
        moves = [g.layer(r) for r in d.f.LAYERS]
        rng = np.random.default_rng(509)
        for s, length in [(cols, 16), (g.eye[:, groups[1]], 5)]:
            y = rng.normal(size=s.shape[1]) + 1j * rng.normal(size=s.shape[1])
            y /= np.linalg.norm(y)
            x = s @ y
            fixed = x.copy()
            waits = g.layer(())
            for j in range(length):
                u = moves[j % 4]
                x = s @ (s.T @ (u @ x))
                y = (s.T @ (u @ s)) @ y
                fixed = waits @ fixed
            np.testing.assert_allclose(x, s @ y, atol=1e-13, rtol=0)
            assert np.linalg.norm(x) ** 2 < (0.94 if length == 5 else 0.996)
            assert abs(np.linalg.norm(s.T @ fixed) - 1) < 1e-12
