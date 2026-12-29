"""Check the pooled contrast, the likelihood projection and the whole word."""

from itertools import product
import json
from math import fsum, log, sqrt

import numpy as np
import pytest

from .. import reader
from . import projection, trial

D = 1/sqrt(5)


def test_lost_contrast():
    axes = [i for i in range(12) if i < reader.turn.network.opp[i]]
    signs = np.array([[reader.turn.network.side(p, q) for q in axes] for p in axes])
    s = signs - np.eye(6)
    assert np.array_equal(s @ s, 5*np.eye(6))
    assert np.linalg.matrix_rank(np.eye(6)+D*s) == 3
    assert np.linalg.matrix_rank(np.eye(6)+0.4*s) == 6


def test_correlated_service_costs_more():
    # Two oblique questions with oriented answers x and y. Check
    # normalization, unchanged marginals and the projection identity.
    for scale in (-0.25, 0.25):
        alt, native, excess = [], [], []
        for x, y in product((-1, 1), repeat=2):
            p = (1+D*x)*(1+D*y)/4
            q = p*(1+scale*(x-D)*(y-D))
            assert q > 0
            alt.append(q)
            native.append(p)
            excess.append(q*log(q/p))
        assert fsum(alt) == pytest.approx(1)
        for axis in (0, 1):
            assert np.allclose(np.reshape(alt, (2, 2)).sum(axis),
                               np.reshape(native, (2, 2)).sum(axis))
        assert fsum(excess) > 0
        assert fsum(x*log(4*x) for x in alt) == pytest.approx(
            fsum(x*log(4*x) for x in native)+fsum(excess))


def test_operator_description_of_complete_words():
    # Recover a directional chart from the same Gram table. Step through
    # all signed answers for one starting port at a time.
    g = np.array([[reader.turn.dot(i, j) for j in range(12)] for i in range(12)])
    values, axes = np.linalg.eigh(g)
    v = axes[:, -3:] * np.sqrt(values[-3:])
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    p = (np.eye(2)+np.einsum("ab,bij->aij", v, sigma))/2
    total = np.zeros((2, 2), dtype=complex)
    for m, b in product(range(12), repeat=2):
        pair = p[b] @ p[m]
        effect = pair.conj().T @ pair
        actual = np.trace(effect @ p, axis1=-2, axis2=-1)
        # Each signed answer can arise with either request orientation.
        assert np.allclose(actual*4/144, (1+g[:, m])*(1+g[m, b])/144, atol=1e-14)
        total += effect*4/144
    assert np.allclose(total, np.eye(2))
    # Three factors per word, repeated for all eight equiprobable masks.
    assert np.allclose(8*np.kron(total, np.kron(total, total))/8, np.eye(8))


def test_entropy_replay():
    results = json.loads((trial.HERE / "results.json").read_text())
    records = json.loads((trial.HERE / "projection.json").read_text())
    routed = [r for r in results if r["rule"] == "routed"]
    assert len(records) == 2
    for series, row in zip(routed, records, strict=True):
        assert series["digest"] == row["digest"]
        sites = series["count"] * (20*5, 80*11)[series["level"]]
        assert sum(row["counts"]) == 6*sites
        assert sum(k for _, _, k in row["pairs"]) == sites
        c, radius, empirical, predicted, minus, plus = projection.analyze(row)
        assert abs(c-D) < radius
        assert min(plus, minus) > log(80)
        assert 0 < empirical < log(2) and 0 < predicted < log(2)
