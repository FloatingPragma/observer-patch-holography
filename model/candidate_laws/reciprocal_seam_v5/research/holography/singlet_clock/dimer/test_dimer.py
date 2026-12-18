"""Tests of the comparison, its exact degeneracy and the link to the Collider."""

import json

from flint import arb, ctx
import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import eye

from .. import charge, replay
from . import crossing, enclose, guides, order, trial, walk


@pytest.mark.collider
def test_collider():
    data = json.loads((replay.HERE / "dimer/columns.json").read_bytes())
    assert replay.collider(vacancy=True) == data


def test_crossing():
    crossing.verify()
    enclose.doublet()


@pytest.mark.parametrize("key", enclose.TARGETS)
def test_enclosure(key):
    enclose.verify(key)


def test_failed_witness():
    with ctx.workprec(100):
        g = walk.Interior(4, 1)
        price, x, tangent = trial.columns(g, .97235, enclose.RADIUS)
        z = walk.angle(-arb(float(price)))
        # A spurious boundary component must be retained, including the spill.
        x[-1] += .00001
        with pytest.raises(ArithmeticError, match="line residual"):
            enclose.residuals(g, z, enclose.pad(x), enclose.pad(tangent))
        with pytest.raises(ArithmeticError, match="continuum"):
            enclose.separation(g, enclose.phases(g.h, 4, arb(1))[0] *
                               enclose.phases(arb(0), 4, arb(-1))[0])


@pytest.mark.parametrize("contrast", (1, -1, 3))
def test_direct(contrast):
    # Every amplitude, in the order of the joint charge, load and electric sector.
    guide = next(guides.guides())
    n = len(guide.homes)
    a = guides.Release(n, contrast)
    ss = charge.release.Sector([(i, i+1) for i in guide.contacts],
                               {i: (5 if i == 0 else 0 if i == 1 else 4) for i in range(n)},
                               a.flux[0, guide.contacts])
    x, y = guides.placements(n)
    idx = np.searchsorted(x*n+y, [v.index(5)*n+v.index(0) for v in ss.words])
    assert np.array_equal(a.flux[x[idx]][:, guide.contacts], ss.fluxes)
    for g, active in zip(a.gates(guide), ss.layers, strict=True):
        np.testing.assert_allclose(g.toarray()[idx][:, idx], expm(-1j*ss._generator(active)),
                                   rtol=0, atol=2e-13)


def test_sealed_order():
    for guide in guides.guides():
        n = len(guide.homes)
        assert (n, len(guide.groups)) == {4: (96, 5), 202: (18, 4)}[guide.level]
        x, y = guides.placements(n)
        pos = x*n+y
        for contrast in (0, 1, -1, 3):
            a = guides.Release(n, contrast)
            s = order.Chart(a, guide)
            rng = np.random.default_rng(42)
            v = rng.normal(size=(len(x), 2))+1j*rng.normal(size=(len(x), 2))
            v /= np.linalg.norm(v, axis=0)
            u = s.to_split(v)
            assert np.linalg.norm(v-s.to_sealed(u)) < 1e-11
            for g in a.gates(guide):
                assert np.max(abs((g.conj().T @ g-eye(len(x))).data), initial=0) < 2e-12
                v = (g @ v)/a.base
            first, second = s.split()
            assert np.linalg.norm(second @ (first @ u)-s.to_split(v)) < 1e-11
            # Every possible near encounter in the interior, both incoming parities.
            bulk = walk.Interior(s.period, contrast)
            for i in (8, 9):
                for r in (-5, -4, -3, -2, -1, 1, 2, 3, 4, 5):
                    col = np.searchsorted(pos, i*n+i+r)
                    value = (second @ first[:, col]).toarray().ravel()
                    for q, dr, shift, z in bulk.terms(i % 2, r):
                        j = 2*(i//2+shift)+q
                        value[np.searchsorted(pos, j*n+j+r+dr)] -= complex(z)
                    assert np.linalg.norm(value) < 2e-12
