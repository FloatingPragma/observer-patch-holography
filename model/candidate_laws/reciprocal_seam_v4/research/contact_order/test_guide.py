"""One occupied reference for charge, spin, exchange, motion and work."""

from itertools import product
from math import pi

import numpy as np
import pytest

from ..internal_charge import loop
from ..internal_charge.contacts import RATE, SIDE, SITES, port
from ..internal_charge.occupied import band as balanced
from ..internal_charge.tree import Tree
from . import banks, impulse, predict, speed
from .guide import Guide


def contains(interval, target):
    assert interval[0] <= target <= interval[1]


@pytest.mark.parametrize("signed", (True, False))
def test_dispersion_isolated_spin_pairs_and_occupied_records(signed):
    s = Guide(Tree(spacing=7), full=True, signed=signed)
    d, g = banks.survey(s)
    code = port((0., 0., 0.), True)
    centre = np.trace(code.conj().T @ (s.h @ code)).real/4
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        v = port(q, True)
        h = (balanced if signed else banks.band)(q, d, g)
        assert np.linalg.norm(s.h @ v-v @ h-centre*v) < 1e-12
        if any(q):
            assert min(abs(np.linalg.eigvalsh(h))) > 1
    vals = np.linalg.eigvalsh(s.h.toarray())
    n = 2*SITES
    np.testing.assert_allclose(vals[n-2:n+2]-centre, [-d, -d, d, d], rtol=0, atol=1e-11)
    assert centre-vals[n-3] > 1 and vals[n+2]-centre > 1
    rng = np.random.default_rng(42)
    a, b = rng.normal(size=(2, s.h.shape[0], 5))
    vectors = np.linalg.qr(a+1j*b)[0]
    assert abs(s.work(vectors).sum()-np.vdot(vectors, s.h @ vectors)) < 1e-11
    results = banks.weigh(s)
    for name, record in results.items():
        assert record["count"]+record["park"] == 129
        assert record["width"] < 1e-10
        sign = {"extra": 1, "hole": -1, "ref": 0}[name]
        assert abs(record["raw"]-sign*6*g-abs(sign)*d) < 1e-10
    for key, z in banks.turns(s).items():
        assert abs(z-(1 if key == "ref" else -1)) < 1e-11
    for axis in range(3):
        check = banks.exchange(s, axis)
        assert abs(check["aligned"]+1) < 1e-11 and abs(check["opposite"]) < 1e-11
    _, packet = banks.occupied(s)
    local = np.linalg.norm(packet.reshape(2, SITES, s.dim, 2)[:, 0, :, 0])**2
    assert local > (.94 if signed else .87)
    loads = np.array(banks.spread(Guide(s.tree, signed=signed)))
    np.testing.assert_allclose(loads.sum(axis=1), 1., atol=1e-10, rtol=0)
    assert abs(loads[0, 0]-local) < 1e-10
    assert loads[2, 0] < .04 and loads[1, 1] > .06 and loads.min() > -1e-10


@pytest.mark.parametrize("signed", (True, False))
def test_twist_and_interference_use_no_stationary_price(signed):
    for stock in (1, 4, 5):
        t = Tree(stock=stock, spacing=7)
        s = Guide(t, signed=signed)
        d = 0 if stock == 4 else banks.survey(s)[0]
        v2 = RATE**2 if signed else RATE*(RATE-d)
        for j in range(3):
            for hole in (True, False):
                rates = impulse.measure(t, j, hole=hole, signed=signed)
                m = impulse.read(rates, 1e-10, hole=hole, signed=signed)
                contains(m["energy"], d)
                contains(m["speed"], np.sqrt(v2))
                contains(m["inertia"], d/v2)
            records = speed.fringe(s, j)
            fit = speed.read(records, 1e-10)
            contains(fit["speed"], np.sqrt(v2))
            contains(fit["energy"], d)
    sample = impulse.sample(t, signed=signed)
    contains(sample["sampled"]["energy"], d)
    contains(sample["sampled"]["inertia"], d/v2)
    assert sample["sampled"]["inertia"][0] > 0
    with pytest.raises(ValueError):
        impulse.read(rates[::-1], 1e-10, signed=signed)
    records[0, -1] = 1-records[0, -1]
    with pytest.raises(ValueError):
        speed.read(records, 1e-10)


def test_same_speed_discriminates_the_laws():
    r = speed.sample()
    a, b = [v["sampled"]["speed"] for v in r["loss"].values()]
    assert a[0]-b[1] > .002
    for value in r["signed"].values():
        contains(value["sampled"]["speed"], RATE)
    assert r["signed"]["lower"]["sampled"]["energy"][0] > .032
    with pytest.raises(ValueError, match="matched"):
        speed.fringe(Guide(Tree(), signed=True))


@pytest.mark.parametrize("signed", (True, False))
def test_survey_predicts_withheld_exposure(signed):
    t = Tree(spacing=7)
    for j in range(3):
        record = predict.compare(t, j, signed=signed, full=(j == 0))
        y = np.array(record["forecast"])
        np.testing.assert_allclose(y, record["probabilities"], atol=1e-10, rtol=0)
        assert np.max(abs(y[:, -1]-np.array(record["same_order"])[:, -1])) > .02
    changed = Guide(t, phase=loop.settings(t), signed=signed, unpolarized=True)
    lo, hi = predict.observe(changed, 0)
    np.testing.assert_allclose(lo, hi, rtol=0, atol=1e-11)
