"""Falsifiers for an isolated, freely transferable sharp line on the occupied guide."""

from itertools import product
from math import pi

import numpy as np
import pytest
from scipy.sparse import eye

from ..charged_ring import fusion
from . import balance, occupied
from .contacts import RATE, REST, SIDE, SITES, Release, axes, port, rates
from .read import motion
from .tree import Tree


def test_isolated_lowest_doublets_and_all_flags():
    np.testing.assert_allclose(balance.clock(), [[p, p] for p in (0, .5, 1, .5, 0)],
                               rtol=0, atol=1e-14)
    s = Release(Tree(), full=True)
    for i, j in product(axes(True), repeat=2):
        expected = 2*np.eye(10) if np.array_equal(i, j) else 0
        np.testing.assert_allclose(i @ j+j @ i, expected, rtol=0, atol=1e-13)
    for path in s.paths:
        assert np.linalg.norm((path @ path.getH()-eye(path.shape[0])).data) < 1e-12
    vals = np.linalg.eigvalsh(s.h.toarray())
    n = 2*SITES
    np.testing.assert_allclose(np.diff(vals[n-2:n+2]), [0, 1/12, 0], rtol=0, atol=1e-12)
    assert vals[n-2]-vals[n-3] > 1 and vals[n+2]-vals[n+1] > 1
    assert vals[0] > 0
    for v, _ in occupied.banks(s).values():
        assert abs(s.work(v).sum()-np.vdot(v, s.h @ v)) < 1e-10
    # The sign flags also price coherent inputs outside the selected route pair.
    rng = np.random.default_rng(42)
    a, b = rng.normal(size=(2, s.h.shape[0], 4))
    z = np.linalg.qr(a+1j*b)[0]
    assert abs(s.work(z).sum()-np.vdot(z, s.h @ z)) < 1e-11


def test_each_pitch_including_zone_edges():
    s = Release(Tree())
    offset = np.trace(port(REST).conj().T @ (s.h @ port(REST)))/4
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        w = port(q)
        free = occupied.band(q, 1/24, RATE)
        assert np.linalg.norm(s.h @ w-w @ free-offset*w) < 1e-12
        if any(q):
            assert min(abs(np.linalg.eigvalsh(free))) > 1
    for change in (dict(polar=False), dict(local=0.), dict(local=.9*RATE)):
        with pytest.raises(ValueError):
            motion(rates(Release(s.tree, **change)))


def test_same_occupations_turn_and_exchange():
    s = Release(Tree(), full=True)
    for key, x in occupied.chart(s).items():
        assert abs(x-(1 if key == "ref" else -1)) < 1e-11
    for j in range(3):
        x = occupied.exchange(s, j)
        assert abs(x["aligned"]+1) < 1e-11 and abs(x["opposite"]) < 1e-11
    audit = fusion.audit(130)
    assert audit["worst"] < 1e-11
    np.testing.assert_allclose(audit["outcomes"], 1/130, rtol=0, atol=1e-12)
    assert abs(audit["copied_hole_fidelity"]-1/130) < 1e-12


@pytest.mark.parametrize("lead,spacing,split", ((0, 1, 1), (2, 4, 1), (0, 1, 2)))
def test_raw_store_price_changes_and_relative_cost(lead, spacing, split):
    s = Release(Tree(lead=lead, spacing=spacing, split=split), full=True)
    fit = motion(rates(s))
    assert fit["offset"][0] < split/24 < fit["offset"][1]
    assert fit["speed"][0] < RATE < fit["speed"][1]
    for j in (0, 1):
        a = occupied.weigh(s, j)
        for record in a["records"].values():
            assert record["load"]+sum(record["stores"]) == 130
            assert record["width"] < 1e-10
        raw = [6*RATE+(7+lead+split-spacing*j)/12,
               -6*RATE-(7+lead-spacing*(1-j))/12]
        np.testing.assert_allclose(a["raw"], raw, rtol=0, atol=1e-10)
        np.testing.assert_allclose(a["relative"], split/24, rtol=0, atol=1e-10)


@pytest.mark.parametrize("hole,store", product((False, True), (0, 1)))
def test_reciprocal_transfer_and_battery_detuning(hole, store):
    s = Release(Tree())
    r = 8-store-int(hole)
    for shift, reverse in ((0, False), (0, True), (-1, False), (1, False)):
        x = balance.expose(s, r+shift, store=store, hole=hole, reverse=reverse, site=17)
        if shift:
            assert x["success"] < .002
        else:
            assert .9998 < x["success"] < x["transfer"] < 1.
            assert abs(x["switch"]) > 1e-5
        assert (x["battery"] > 0) == (hole != reverse)
        assert abs(sum(x[k] for k in ("field", "exchange", "store", "neutral", "battery"))
                   - x["switch"]) < 2e-10
