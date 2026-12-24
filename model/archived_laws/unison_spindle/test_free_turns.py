"""Cross-check near-full placements, exceptional periods and a new drive."""
from itertools import product
from math import isqrt, log, pi

import numpy as np
import pytest

from . import charged_flight as cf, coast, free_turns as ft, joint_coast as jc, together
from . import test_coast as independent


def test_domains_and_roots():
    r = ft.collect()
    histories = list(r["histories"].values())
    assert len(histories) == 4 and all(h["arrows"] == 4640 for h in histories)
    assert sum(h["active"] for h in histories) == 9174
    assert sum(h["seals"] for h in histories) == 1280
    assert sum(h["segments"] for h in histories) == 492240
    assert r["classes"] == 5119
    assert r["repeats"] == [[["L2-7093", 138, 2, 43874375], ["L2-8093", 205, 1, 631791]]]
    assert r["special"] == [["L2-6093", 158, 2, 20*2657**2]]
    assert r["squared"] == 7147
    a, b = [v[-1] for v in r["repeats"][0]]
    assert isqrt(a*b)**2 == a*b


def test_incoming():
    # Until a trigger, all previous instances of this leg stay at home.
    # Trace the current one backwards through earlier appointments only.
    info, _, signs = cf.delivery("L2-6093")
    words = cf.clock.sphere._codes(info).reshape(320, -1, 3).astype(int)
    peers = info["partners"]
    count = squared = 0
    for t, reading in enumerate(signs[:, 158]):
        if not reading:
            count += 1
            continue
        i, k = 158, 2
        while k:
            k -= 1
            w = words[i, t, k]
            if w//27 != w//3 % 3 and (w//27+w//9 % 3) % 2:
                old, i = i, peers[i][k]
                k = peers[i].index(old)
        squared += (count+1)**2 if i == 158 else count*count+1
        count = 0
    assert squared+count*count == 7147


@pytest.fixture(scope="module")
def paths():
    return coast.prepare("L2-6093")


@pytest.mark.parametrize("index", range(3))
def test_derivatives_and_rectangle(paths, index):
    data, tracks = paths
    track = tracks[index]
    panel, compact = jc.short(data, track)
    age_one = data[0]["age"] == 1
    assert age_one.sum() == len(panel[0]) == 895
    s, x = (1+track.floor)/2, 157*pi
    u, du = compact.elapsed(s)
    p, ds, _ = coast.propagate(panel, u, du, x, cf.RHO*x)
    _, dx, _ = coast.propagate(panel, u, du, x, cf.RHO*x, vary_rate=True)
    ref = cf.clock.chance(panel[0], cf.LOW, cf.RHO*cf.LOW)
    sign = np.where(panel[0]["plus"], 1., -1.)

    def raw(rate, scale):
        full, _ = track.elapsed(scale)
        return coast.propagate(data, full, full, rate, cf.RHO*rate)[0][age_one]

    np.testing.assert_allclose(p, raw(x, s), rtol=0., atol=1.e-10)
    for exact, diff in ((ds, raw(x, s+1.e-7)-raw(x, s-1.e-7)),
                        (dx, raw(x+1.e-7, s)-raw(x-1.e-7, s))):
        np.testing.assert_allclose(exact, diff/2.e-7, atol=1.e-5, rtol=2.e-6)
    lower = jc.cell(panel, compact, ref, x-.002, x+.002, s-.00001, s+.00001)
    for i, j in product((-1, 0, 1), repeat=2):
        prob = .5+sign*(raw(x+i*.002, s+j*.00001)-.5)
        assert np.log(ref/(prob+coast.ALLOWANCE)).sum() >= lower


@pytest.mark.parametrize("key", list(independent.SAVED))
def test_fast_flights(key):
    # Integrate each geodesic by quadrature and move all five components
    # at all addresses. Scaling duration here implements the changed rate.
    info, tape, signs = cf.delivery(key)
    mesh = independent.reader.layout(info)
    data, tracks = coast.prepare(key)
    steps = min(cf.STOP, len(signs))
    trials = [(t, .999, 157*pi) for t in tracks]+[(tracks[2], .851, 7*pi)]
    spans = np.stack([independent.integrate(key, mesh, t.ratio, s, steps)*(x/cf.LOW)
                      for t, s, x in trials])
    ref = independent.direct(info, tape, signs, spans)
    for k, (t, s, x) in enumerate(trials):
        panel, reduced = jc.short(data, t)
        d = panel[0]
        u, du = reduced.elapsed(s)
        p = coast.propagate(panel, u, du, x, cf.RHO*x)[0]
        raw = ref[k, d["write"]-1, d["receiver"], 0]
        np.testing.assert_allclose(p, raw, atol=coast.ALLOWANCE, rtol=0.)


def test_rejection_and_survival(paths):
    data, tracks = paths
    result = jc.cover(data, tracks[0], turns=1)
    assert result["signs"] == 895 and result["lower"] > log(100)
    # A tiny placement with the opening rate can evade this comparison.
    t = jc.replace(tracks[1], floor=1.e-7)
    panel, compact = jc.short(data, t)
    ref = cf.clock.chance(panel[0], cf.LOW, cf.LOW*cf.RHO)
    lower = jc.cell(panel, compact, ref, cf.LOW, cf.LOW, t.floor, t.floor)
    assert abs(lower) < .01
    with pytest.raises(ValueError):
        jc.cover(data, t, turns=0)


def test_together():
    assert together.leakage(cf.LOW) > .997
    assert together.leakage(12*cf.LOW) < .002
    assert .987**4*.988**2 > .926
    for z in (0, 1/6, .2, 1., 2., 2.7, 11., 41., 159.):
        x = z*pi
        each = together.leakage(x)
        assert abs(each-together.full(x)) < 1.e-11
        assert abs(together.full(x, 1)-.96) < 1.e-11
        assert abs(together.full(x, port=1)) < 1.e-11
        if z >= 2:
            assert each <= 8/35
    # Each split pulse restores exact aliases, including the longer control.
    for n in (1, 2, 9, 64):
        control = together.full(12*cf.LOW, n)
        assert abs(control-together.full(12*(cf.LOW+2*pi*n), n)) < 1.e-10
        p = together.full(cf.LOW, n)
        assert abs(p-together.full(cf.LOW+2*pi*n, n)) < 1.e-11
    assert abs(p-together.leakage(cf.LOW)) < 1.e-4
