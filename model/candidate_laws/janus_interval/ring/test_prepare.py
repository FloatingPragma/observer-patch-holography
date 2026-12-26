"""Check the directed preparation before using any empirical fit."""

from collections import Counter
from itertools import product
import json

import numpy as np
import pytest
import sympy as sp

from ...janus import law as janus, network
from ...janus_carry.trial import neighbours
from . import law, prepare, reader


def test_seeds():
    # Condition on any incident direction. Sum over request, pole and next request.
    for p in network.ports:
        counts = Counter()
        for q, u, v in product(network.ports, repeat=3):
            x, y = janus.reports(p, q, u)
            s = network.side(q, v)
            for i, weight in enumerate(janus.weight(q, u)):
                counts[s, x, x*y, i] += weight
        for args in product((-1, 1), repeat=3):
            assert counts[args+(0,)] == 40*12*12//8
            assert counts[args+(1,)] == 0
    alphabet = set()
    for x, w, s, r in product((-1, 1), repeat=4):
        value = law.paired(janus.Page(x, 0, x*w, w), s, r)
        assert abs(value)-5 == (3*s+4*x+w)//2
        assert np.sign(value) == r
        alphabet.add(value)
    assert len(alphabet) == 14


def test_preparation_has_no_early_readout():
    with pytest.raises(ValueError, match="incoming mean"):
        list(reader.measure([], 4, [], prime=True))
    with pytest.raises(ValueError, match="unfiltered"):
        law.settle(0, 16500000, prime=True, memory=True)


def test_least_affine_power():
    z = sp.Symbol("z")
    g = sp.Rational(1, 2)+2*z/3
    assert sp.expand(4*(1-z)*g**2-1-z*(3-4*z)*(5+4*z)/9) == 0
    # Positive weights up to renaming and sign choices. The first stream also runs back.
    candidates = []
    for a, b, c, d in product(range(7), repeat=4):
        if b < c or a*d != 6 or a*a+b*b+c*c+d*d != 30:
            continue
        n = len({a*s+b*x+c*w for s, x, w in product((-1, 1), repeat=3)})
        candidates.append((n, a, b, c, d))
    assert sorted(candidates) == [(7, 3, 4, 1, 2), (8, 2, 4, 1, 3)]


@pytest.mark.parametrize("level", [0, 1])
def test_prepared_covariance(level):
    _, faces, _ = reader.surface(neighbours(level))
    arcs = [(i, j) for i, row in enumerate(faces) for j in row]
    t = np.zeros((len(arcs), len(arcs)), dtype=np.int64)
    dest = np.zeros((len(faces), len(arcs)), dtype=np.int64)
    for k, (i, j) in enumerate(arcs):
        dest[j, k] = 1
        for v in faces[j]:
            t[arcs.index((j, v)), k] = 30//len(faces[j])-15*(v == i)
    g = np.hstack((3*t+2*t.T, 4*t, t))
    gram = g @ g.T
    assert np.array_equal(t @ gram @ t.T, 225*gram)
    adj = np.array([[int(j in row) for j in range(len(faces))] for row in faces])
    sizes = adj.sum(axis=0)
    # Terminal sums, before division by the sizes and the preparation scale 90.
    cov = dest @ gram @ dest.T
    assert np.array_equal(cov, 4050*np.diag(sizes)+180*(adj*(30//sizes)) @ adj)
    assert np.array_equal(2*dest @ t @ gram @ dest.T, (adj*(30//sizes)) @ cov)
    beta = np.linalg.eigvalsh(adj / np.sqrt(sizes[:, None]*sizes))[0:-1]
    raw = 2*np.sqrt(1-beta**2)
    for arm, ratios in enumerate((raw, raw*(0.5+2*beta**2/3))):
        assert min(ratios) > 1
        values = (max(ratios)-1, np.mean((ratios-1)**2),
                  (ratios.max()-ratios.min())/(ratios.max()+ratios.min()))
        reference = [
            [(0.959592, 0.757984, 0.045549), (0.132941, 0.010107, 0.046600)],
            [(0.991079, 0.730771, 0.281790), (0.167206, 0.008439, 0.073510)],
        ][level][arm]
        assert values == pytest.approx(reference, abs=1e-6)


@pytest.mark.parametrize("level", [0, 1])
def test_prepared_books(level):
    data = prepare.collect(level)
    assert data == json.loads(prepare.RECORD.read_text(encoding="utf-8"))[level]
    if level:
        for t in (6, 8, 10):
            row = data[str(t)]
            assert row["prepared_excluded"] == 0
            assert row["places"] == 41*80*3*4
            assert row["affected"] > 0
            if t == 10:
                assert row["silent_different"] == row["reversed_different"] == 0
