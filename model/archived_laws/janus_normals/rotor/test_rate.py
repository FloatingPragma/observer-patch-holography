"""Cross-check the measured turns, stationary references and two-sign bound."""
from itertools import product
from math import cos, log, pi, sin, sqrt
from multiprocessing import Pool
import os

import numpy as np
import pytest

from . import nearest, rate, ring
from .. import law
from ...janus import network


def test_native_scores():
    # Evaluate the integer encodings against a Cartesian rotation in the
    # independent three-anchor chart, including every tie and antipode.
    v = law.V
    for p in law.PORTS:
        a = v[p]
        cross = np.cross(v, a)
        proj = v-(v@a)[:, None]*a
        f = cos(pi/5)*proj+sin(pi/5)*cross
        tilt = cos(pi/5)*cross-sin(pi/5)*proj
        for r, q in product(law.PORTS, repeat=2):
            b = v[q]
            _, x, y, i, j = rate.components(p, r, q)
            assert abs((x+y*sqrt(5))/5-proj[r]@b) < 1e-12
            assert abs(i*rate.VOLUMES[1]+j*rate.VOLUMES[2]-cross[r]@b) < 1e-12
            base, diff = rate.predictions(rate.contrast(p, r, q))
            assert abs(3*base-v[r]@b) < 1e-12
            assert abs(3*diff-(f[r]-proj[r])@b) < 1e-12
            for u in law.PORTS:
                coeff = ring.predictors(p, u, r, q)
                directions = a@b, f[u]@b, tilt[u]@b, (f[r]-proj[r])@b
                for k, (s, h, l, m, n) in enumerate(coeff):
                    assert s == int(np.sign(round(directions[k], 10)))
                    expected = v[r]@b if k == 3 else a@b/sqrt(5)
                    assert abs(ring.value(h, l)-s*expected) < 1e-12
                    assert abs(ring.value(m, n)-s*directions[3 if k == 3 else 1]) < 1e-12


def test_sign_codes():
    # All 4096 deterministic sign codes for one axis. Test independence
    # on the 12 actual input directions, then symmetry around the axis.
    v = law.V
    p = v[0]
    codes = np.array(list(product((-1, 1), repeat=12)))
    probs = (1+v@v.T)/12
    means = np.einsum("ui,ki,ij->kuj", probs, codes, v)
    fixed = np.max(abs(means-means[:, :1]), axis=(1, 2)) < 1e-10
    assert fixed.sum() == 64
    assert np.array_equal(fixed, (codes[:, network.opp] == -codes).all(axis=1))
    orbit = np.flatnonzero(abs(v@p-1/sqrt(5)) < 1e-9)
    equiv = fixed & (codes[:, orbit] == codes[:, orbit[:1]]).all(axis=1)
    assert equiv.sum() == 4
    radii = means[:, 0]@p
    forward = equiv & (radii > 0)
    assert forward.sum() == 2
    assert np.allclose(sorted(radii[forward]), [(sqrt(5)-1)/6, rate.RHO])
    assert np.array_equal(codes[forward & (codes[:, 0] == 1)], [np.sign(v@p)])


def test_modular_turn():
    # Exponentiate the density matrix, including its sign convention.
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])

    def density(a):
        return (np.eye(2)+np.einsum("i,ijk->jk", a, sigma))/2

    for a in law.V:
        for rho in [rate.RHO, (sqrt(5)-1)/6, 1/sqrt(5)]:
            gap = log((1+rho)/(1-rho))
            e, b = np.linalg.eigh(density(rho*a))
            u = (b*e**(1j*pi/(5*gap)))@b.conj().T
            for v in law.V:
                out = np.einsum("ij,kji->k", u@density(v)@u.conj().T, sigma)
                ref = rate.C*v+rate.S*np.cross(v, a)+(1-rate.C)*(v@a)*a
                assert np.max(abs(out-ref)) < 1e-12


def test_rate_records():
    rows = rate.records()
    assert len(rows) == 2
    for level, row in enumerate(rows):
        assert len(row["homes"]) == 20*4**level
        assert row["first"] == 52800000+level*100000
        assert row["count"] == (4096, 8192)[level]
        assert len(bytes.fromhex(row["digest"])) == 32
        for home in rate.individual(row):
            for (_, lo, hi), target in zip(home, [rate.RHO, rate.C, rate.S], strict=True):
                assert 0 < lo < target < hi
        sizes = ((9, 8, 1), (20, 40, 12))[level]
        for (g, coded, raw, target), size in zip(rate.pooled(row), sizes, strict=True):
            assert sum(map(sum, row["coded"][g])) == size*row["count"]
            for (_, lo, hi), t in zip(coded, [rate.RHO/sqrt(5), rate.RHO], strict=True):
                assert lo < t < hi
            assert raw[1] < target < raw[2]
            if g == "local":
                assert raw[0] == target == 0
            else:
                assert raw[1] > 0

def test_witness_bound():
    # Coordinates a+b*d as exact pairs. Check all nonzero directions
    # and ordered witness outcomes, before any choice of acceptance.
    from fractions import Fraction as F

    def times(a, b, x, y):
        return a*x+F(1, 5)*b*y, a*y+b*x

    # Multiplicity, u.r, 4X, Z=P.r-d.
    classes = [(1, (0, -1), (0, 0), (1, -1)), (1, (0, 1), (0, 0), (-1, -1)),
               (1, (1, 0), (-4, 0), (0, -2)), (2, (0, -1), (-1, 5), (0, 0)),
               (2, (0, 1), (1, -5), (0, -2)), (2, (0, 1), (-1, -5), (0, 0)),
               (2, (0, -1), (1, 5), (0, -2))]
    total = [0, 0]
    table = []
    one = []
    for mult, (a, b), x, z in classes:
        # With one witness, X and the uncentred projection Z+d
        # give a certificate against every positive common radius.
        single = []
        for s in (-1, 1):
            weight = times(1+a, b, 1, s)
            bound = times(*x, *weight)[0]+times(z[0], z[1]+1, *weight)[1]
            single.append(F(60*mult, 24)*bound)
        one.append(single)
        row = []
        for s, t in product((-1, 1), repeat=2):
            weight = times(*times(1+a, b, 1, s), 1, t)
            witness = times(*x, *weight)[0]/F(4)+times(*z, *weight)[1]
            row.append(F(60*mult, 48)*witness)
            if witness == 0:
                for i, part in enumerate(weight):
                    total[i] += F(mult, 48)*part
        assert row[1] == row[2]
        table.append([row[0], row[1], row[3]])
    assert table == [[-6, -2, 0], [0, -2, -6], [-9, -6, -9], [-3, -1, 0],
                     [-3, -4, -9], [0, -1, -3], [-9, -4, -3]]
    assert total == [F(1, 10), 0]
    assert one == [[-5, 0], [0, -5], [-25, -25], [-10, 0],
                   [0, -10], [0, -10], [-10, 0]]


def test_all_filters():
    d = 1/sqrt(5)
    v = law.V
    marks = {-1: 5*(1-d)/12, 0: 1/6, 1: 5*(1+d)/12}
    for p, u in product(law.PORTS, repeat=2):
        weights = {}
        for r in law.PORTS:
            for a, b in product(marks, repeat=2):
                prob = (1+v[r]@v[u])/12*marks[a]*marks[b]
                for group, keep in ring.accept(p, u, r, (a, b)):
                    weights.setdefault(group, np.zeros(12))[r] += prob*keep
        for g, w in weights.items():
            assert abs(sum(w)-ring.FRACTIONS[g]) < 1e-12
            target = d*v[p]
            if g == "control":
                target = target+(v[u]+d*v[p])/2
            assert np.max(abs(w@v/sum(w)-target)) < 1e-12


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_contacts():
    root = os.environ["OPH_REPLAY_KERNEL"]
    with Pool(2) as pool:
        for level in (0, 1):
            for module in (rate, ring):
                trial = module.trial(root, pool, level, count=12)
                assert trial["count"] == 12
                if module is ring:
                    assert [list(t) for t in trial["paths"]] == ring.records()[level]["paths"]

def test_ring_records():
    rows = ring.records()
    assert len(rows) == 2
    for level, row in enumerate(rows):
        assert len(row["paths"]) == (1, 10)[level]
        assert row["first"] == 53000000+level*100000
        assert row["count"] == (4096, 8192)[level]
        assert len(bytes.fromhex(row["digest"])) == 32
        assert len(set(sum(row["paths"], []))) == 4*len(row["paths"])
        assert set(row["bins"]) == set(ring.FRACTIONS)
        assert sum(sum(v[0]) for g, v in row["bins"].items() if g != "control") == (
            len(row["paths"])*row["count"])
        assert sum(row["bins"]["control"][0]) == sum(row["bins"]["far"][0])
        assert row["bins"]["far"][0] == ([1182, 77], [23369, 1788])[level]
        for g, k, mean, delta, target in ring.estimates(row):
            assert abs(mean-target) < delta
            if k == 4:
                assert (mean > delta) == (level == 1 or g in ("near", "control"))
            if k == 2 and g == "control":
                assert mean > delta
            if k == 2 and g == "far" and level:
                assert mean+delta < .09


def test_immediate_reversal(monkeypatch):
    # This is an audit of adjacency in the transport, not a local clock.
    calls = []
    transport = network.transmit

    def trace(level, i, j, payload):
        calls.append((i, j, payload))
        return transport(level, i, j, payload)

    monkeypatch.setattr(network, "transmit", trace)
    for level, h in enumerate((2, 8)):
        for seed in range(3):
            calls.clear()
            _, _, book = nearest.independent((level, seed))
            for a, b, slot in [(h, 0, 0), (0, h, 2)]:
                q, w, x, y = book[a][slot]
                triple = [(a, b, (q, x)), (a, b, (q, y)), (b, a, (q, w))]
                assert any(calls[k:k+3] == triple for k in range(len(calls)-2))
