"""Recover all labelled directions and test the propagation and dual inequalities."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import sweep as s


def blocks(sector, space):
    n = 4 * space.size
    base = {
        key: np.zeros((len(sector.words), n * (1 + (key.startswith("mixed")))))
        for key in ("symmetric", "alternating", "mixed0", "mixed1")
    }
    for row, word in enumerate(sector.words):
        ix = np.flatnonzero(word)
        rank = list(ix).index(word.index(5))
        tag = [x - 1 for x in word if 0 < x < 4]
        p = 4 * int(s.b.indices(ix)) + rank
        sign = (-1) ** sum(x > y for x, y in combinations(tag, 2))
        base["symmetric"][row, p] = 1 / np.sqrt(6)
        base["alternating"][row, p] = sign / np.sqrt(6)
        for j in range(2):
            base["mixed" + str(j)][row, 2 * p : 2 * p + 2] = (
                s.BASIS[tag, j] @ s.BASIS / np.sqrt(3)
            )
    return base


def test_all_labelled_words():
    edges = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
    sector = Sector(edges, dict(enumerate([1, 0, 5, 2, 0, 3])), [1, -2, -1, 1, -1])
    assert sector.exterior == (0,) * 6
    space = s.b.Space(0, 5)
    blocks_by_type = blocks(sector, space)
    basis = np.hstack(list(blocks_by_type.values()))
    np.testing.assert_allclose(basis @ basis.T, np.eye(360), atol=5e-15, rtol=0)
    prices = [sector._generator(layer) for layer in sector.layers]
    pulse = [expm(-1j * h) for h in prices]
    plans = s.b.layers_for(
        space, [[edges[i][0] for i in layer] for layer in sector.layers]
    )
    phases = np.exp(-1j * space.cost / 108)
    for key, q in blocks_by_type.items():
        kind = key.rstrip("01")
        h = s.hamiltonian(space, kind, len(plans), exits=False)
        np.testing.assert_allclose(
            sum(prices) @ q / len(prices), q @ h, atol=2e-14, rtol=0
        )
        n = q.shape[1]
        w = np.eye(n, dtype=complex).reshape((space.size, 4, -1))
        direct = q
        for u, plan in zip(pulse * 3, plans * 3, strict=True):
            direct = u @ direct
            s.advance(w, space, plan, phases, kind, 0, 5)
            np.testing.assert_allclose(
                q @ w.reshape((n, n)), direct, atol=2e-14, rtol=0
            )


def test_low_rank_bound_without_eigenvector_assumptions():
    rng = np.random.default_rng(190)
    q, _ = np.linalg.qr(rng.normal(size=(18, 9)) + 1j * rng.normal(size=(18, 9)))
    w = rng.normal(size=(9, 4)) / 20
    low = 0.24 * np.eye(9) - w @ w.T
    y = q[:6]
    p = y.conj().T @ y
    for scale in (0.0, 0.02, 0.9):
        d = s.candidate(w.T @ p @ w, w.T @ w, 0.24, scale)
        assert np.linalg.eigvalsh(low + scale * p)[0] > d
    # Replacing the full terminal complement by zero removes an essential term.
    with pytest.raises(np.linalg.LinAlgError):
        s.positive(np.diag([0.1, -0.02]))
    h = s.hamiltonian(s.b.Space(1019, 1031), "symmetric")
    _, p0 = s.b.Space(1019, 1031).ground(7, 1)
    assert abs(p0[0] - 0.14167452) < 1e-8
    x = s.b.Space(1019, 1031)
    g, _ = x.ground(7, 1)
    for kick, lower, upper in ((np.pi / 8, 0.17804, 0.17805), (np.pi, 1.09, 1.10)):
        z = (g * np.exp(1j * kick * (x.x - s.b.CENTER).sum(axis=0)[:, None])).ravel()
        assert lower < (z.conj() @ (h @ z)).real < upper


def test_certificate():
    data = s.run()
    s.b.check(data, json.loads(Path(s.__file__).with_suffix(".json").read_bytes()))
    assert data["rows"]["7"]["complete_separation"] >= 0.183
    for width, lower in zip(s.WIDTHS, [0.00445, 0.1368, 0.2718], strict=True):
        row = data["rows"][str(width)]
        assert row["implied"] > lower
        assert all(
            (t["price_plus_penalty"] - 0.17805) / row["penalty"] > lower
            for t in row["stops"]
        )
