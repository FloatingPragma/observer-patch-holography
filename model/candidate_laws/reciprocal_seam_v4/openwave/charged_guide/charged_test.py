"""Compare all colour effects to a full-word sector and verify guide bounds."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import Sector
from . import charged as m


@pytest.mark.parametrize("side", [1, -1])
def test_full_words(side):
    # Small path, nonuniform priorities. A distant lower contributes only
    # the fixed incoming field and a scalar to this side of the cut.
    edges = [(2, 3), (1, 2), (3, 4), (0, 1)]
    service = Sector(
        edges,
        dict(enumerate([1, 2, 3, 0, 0])),
        [min(x + 1, 3) - (3 if side < 0 else 0) for x, _ in edges],
    )
    words = list(combinations(range(5), 3))
    f = m.Flight(0, 4, words, side)
    order = [[edges[j][0] for j in layer] for layer in service.layers]
    for layer in order * 3:
        f.step(layer)
    v = np.column_stack([service.evolve(9, x) for x in np.eye(60)])

    # Compare the *entire* 60x60 effect spectrum, independently of basis.
    def detector(x, y, z):
        return (z - x == 2) | ((x == 1) & (y == 2))

    mask = np.array([detector(*np.flatnonzero(word)) for word in service.words])
    ref = np.linalg.eigvalsh(v[mask].conj().T @ v[mask])
    w = f.v[detector(*f.x)]
    t = w[:, :, 2:].reshape(len(w), 10, 2, 2).transpose(0, 2, 1, 3).reshape(-1, 20)
    actual = np.sort(
        np.concatenate(
            [np.linalg.eigvalsh(a.conj().T @ a) for a in (w[:, :, 0], w[:, :, 1], t, t)]
        )
    )
    np.testing.assert_allclose(actual, ref, rtol=0, atol=3e-13)
    assert abs(max(f.maxima(detector(*f.x))) - ref[-1]) < 3e-13


def test_guide():
    receipt = m.run()
    m.check(receipt, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    for k, hi, move in [("right", 0.251, 0.122), ("left", 0.214, 0.086)]:
        t = receipt[k]
        assert t["colour_cone"] == [1003, 1047]
        assert max(t["maxima"]["7"]) < hi
        assert max(t["beyond_seven"]) < move
        assert max(t["maxima"]["9"]) < 0.402
        assert max(t["maxima"]["17"]) > 0.89
        first, second = t["stops"][:2]
        assert np.ptp(first["packed"]) < 1e-13
        assert second["packed"][0] - second["packed"][1] > 0.10
        last = t["stops"][-1]
        assert last["lower_moved"] > 0.89
        assert max(last["short"]) < 0.081
