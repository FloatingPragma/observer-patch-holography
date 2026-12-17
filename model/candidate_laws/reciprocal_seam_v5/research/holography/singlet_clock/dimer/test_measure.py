"""Check the supplied apparatus, both clocks, all stops and the held detector."""

import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.spatial.distance import pdist

from .. import replay
from . import dates, guides, observe, prepare, reader

HERE = replay.HERE / "dimer"


def test_reproduction():
    data, key = observe.simulate()
    assert data == json.loads((HERE / "counts.json").read_bytes())
    assert key == json.loads((HERE / "key.json").read_bytes())


def test_clocks():
    total = 0
    key = json.loads((HERE / "key.json").read_bytes())
    for (guide, run, tags), expected in zip(reader.decode(), key, strict=True):
        assert tags == expected
        p, q, extra = dates.signatures(guide)
        assert pdist(p, "chebyshev").min() > .02
        assert pdist(np.column_stack((q, extra)), "chebyshev").min() > .02
        assert np.max(abs(q[0]-q[1])) < 1e-12
        assert np.sum(pdist(q, "chebyshev") <= 2*dates.ERROR) == 1
        for tag, panel in zip(tags, run["panels"], strict=True):
            a, b, both = dates.decode(guide, panel)
            assert a == both == (tag,)
            assert b == ((0, 1) if tag in (0, 1) else a)
        assert dates.decode(guide, run["averaged"]) == ((), (), ())
        with pytest.raises(ValueError, match="unresolved"):
            dates.read(guide, run["averaged"])
        total += (len(tags)+1)*(p.shape[1]+q.shape[1]+1)
        total += len(run["flights"])*2*5+len(run["beats"])*8
    assert total < dates.LIMIT


def test_flights():
    for guide, run, tags in reader.decode():
        n = len(guide.homes)
        x, y = guides.placements(n)
        assert not prepare.flight(guide)[np.maximum(x, y) >= (8 if n == 18 else 40)].any()
        rows = list(reader.flights(run, tags))
        assert len(rows) == 16
        for (c, _, t), free, ref, copied, upper in rows:
            assert abs(free["home"]-free["contact"]) <= 2*dates.ERROR
            assert free["same"] == copied["same"] == 0
            assert free["far"] > copied["far"]+2*dates.ERROR
            if t == (11 if n == 18 else 60):
                assert free["far"]-dates.ERROR > upper+.19
                assert free["far"]-dates.ERROR > (.63 if n == 18 else .48)
                if abs(c) == 1 and n == 96:
                    assert free["far"]-dates.ERROR > .77
            elif n == 18:
                assert free["far"]+2*dates.ERROR < ref["far"]
            else:
                assert free["far"]-dates.ERROR > upper


def test_beats():
    rows = [r for guide, run, tags in reader.decode() for r in reader.beats(guide, run, tags)]
    assert len(rows) == 32
    assert min(r["rotating"] for r in rows) > .003
    assert sum(r["modulus"] > 0 for r in rows) == 30
    for r in rows:
        if r["detector"] == "adjacent":
            assert r["modulus"] > 0


def generator(n, contrast, active):
    """Independent whole matching on pairs, using the involution of each active link."""
    x, y = guides.placements(n)
    f = guides.fields(n, contrast)
    flux = f+3*(np.arange(n-1) < np.arange(n)[:, None])
    energy = np.sum(flux**2, axis=1)/108 if contrast else np.zeros(n)
    h = diags(energy[x], format="csr")
    pos = x*n+y
    for i in active:
        swap = np.arange(n)
        swap[i:i+2] = [i+1, i]
        dest = np.searchsorted(pos, swap[x]*n+swap[y])
        changed = np.flatnonzero(dest != np.arange(len(pos)))
        h += csr_matrix((np.full(len(changed), np.pi/4), (changed, changed)),
                        shape=h.shape)
        h -= csr_matrix((np.full(len(changed), np.pi/4), (changed, dest[changed])),
                        shape=h.shape)
    return h


def test_long_release():
    guide = list(guides.guides())[1]
    n = len(guide.homes)
    x, y = guides.placements(n)
    probe = np.column_stack((prepare.flight(guide),
                             np.exp(1j*(x*x+y*y))/np.sqrt(len(x))))
    for contrast in (0, 1, -1, 3):
        release = guides.Release(n, contrast)
        for group, layer in zip(guide.groups, release.gates(guide), strict=True):
            evolved = expm_multiply(-1j*generator(n, contrast, group), probe)
            assert np.linalg.norm(evolved-layer @ probe) < 2e-12
