"""Rebuild predicted ports with altered order, including all inactive prices."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import collapse as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_text())


def test_replay_and_no_coherence():
    check(c.read(), DATA)
    ports = np.full((c.TRAIN + 2, 2), 0.5)
    ports[0] = [1, 0.5]
    with pytest.raises(ValueError, match="Incomplete"):
        c.decode(ports, 6)


def test_loops_close_off_guide():
    edges = list(pairwise(DATA["chart"]["holders"]))
    all_edges = set(c.vacuum.modes()[0].seams)
    for edge, path in zip(edges, DATA["returns_on_exterior"], strict=True):
        assert (path[-1], path[0]) == edge
        for i, j in pairwise(path):
            assert tuple(sorted((i, j))) in all_edges
            assert (i, j) not in edges and (j, i) not in edges


def sweep(d, layers):
    f = np.eye(len(d))
    for layer in layers:
        h = np.diag(d)
        for i, j, g in layer:
            diff = np.eye(len(d))[i] - np.eye(len(d))[j]
            h += g * np.outer(diff, diff)
        f = expm(-1j * h) @ f
    return f


@pytest.mark.parametrize("fine", [False, True])
@pytest.mark.parametrize("sign", [-1, 1])
def test_reflected_schedule(fine, sign):
    g, chi, _ = c.extent.calibration()
    for n in (6, 12):
        u = sign * c.probe(n, fine)
        d = 8 * chi * np.r_[0, u.cumsum()]
        groups = [[0, 2, 4], [1, 3], []]
        if n == 12:
            groups = [a + [n - 2 - j for j in a] for a in groups]
            groups[-1] = [5]
        f = sweep(d, [[(j, j + 1, g) for j in a] for a in groups])
        if n == 6:
            small = f
        else:
            fold = np.vstack([np.eye(6), np.eye(6)[::-1]]) / np.sqrt(2)
            np.testing.assert_allclose(f @ fold, fold @ small, atol=1e-13)
        trial = DATA["guides"][str(n)]["fine" if fine else "broad"]
        p = np.array(trial["plus" if sign == 1 else "minus"]["ports"])
        t = [*range(c.TRAIN + 1), c.HOLD]
        z = [np.linalg.matrix_power(f, k)[0, 0] for k in t]
        np.testing.assert_allclose((2 * p - 1) @ [1, 1j], z, atol=1e-13, rtol=0)


def test_return_order_tree_and_cycle_control():
    edges = [(0, 1, 0.4), (1, 2, 0.65), (1, 3, 0.77), (3, 4, 0.56)]
    for cyclic in (False, True):
        if cyclic:
            edges.append((2, 4, 0.73))

        def diagonal(order):
            f = sweep([-0.12, 0.18, 0.1, 0.02, -0.17], [[e] for e in order])
            return np.array([np.diag(np.linalg.matrix_power(f, k)) for k in range(9)])

        base = diagonal(edges)
        other = diagonal(edges[:2] + [edges[3], edges[2]] + edges[4:])
        assert (
            max(abs(base - other).ravel()) > 0.01
            if cyclic
            else np.allclose(base, other, atol=1e-13, rtol=0)
        )
