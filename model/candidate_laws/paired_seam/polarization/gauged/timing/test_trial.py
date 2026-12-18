"""Tests of the common exposure and of the inactive-curvature comparison."""

from dataclasses import replace
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from ..balanced import curved_error
from .invert import durations, outward
from .reader import Band
from .trial import Schedule, calculate, compare, emit, wiring


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_three_observers_and_two_releases(level):
    settings = Schedule()
    out = calculate(level, settings)
    keys = [0, *(p["receiver"] for p in out["appointments"][:2])]
    comp = out["comparison"]
    for x, h in zip(keys, settings.ticks, strict=True):
        relative = out["local_weak_over_colour"][x]
        assert 1.494 < relative.low < 1.5 < relative.high < 1.506
        tick = comp["ticks"][x]
        assert tick.low <= h <= tick.high
        assert tick.high-tick.low < 7e-8
        for label, m in (("weak", 12), ("tag", 12), ("colour", 8)):
            measured = comp["local"][x][label]
            assert m-.001 < measured.low < m < measured.high < m+.001
    ratio = settings.ticks[2]/settings.ticks[0]
    for b in (comp["direct"], comp["via_middle"]):
        assert b.low <= ratio <= b.high < 1
    assert comp["first"].low > 1
    for j, coarse in enumerate(out["flip_only"]):
        trial, reference = ((0, 1), (2, 1), (2, 0))[j]
        read, launch = coarse["read_over_launch"], coarse["launch_over_read"]
        allowed, rejected = (launch, read) if j == 0 else (read, launch)
        assert not rejected
        interval, = allowed
        r = settings.ticks[trial]/settings.ticks[reference]
        assert .7 < interval.low < r < interval.high < .961
    for p, dt in zip(out["appointments"], settings.delays, strict=True):
        window, = p["windows"]
        delay = window["duration"]
        assert delay.low <= dt <= delay.high
        assert delay.high-delay.low < .00036
        if p["source"]:
            continue
        y = p["receiver"]
        broad = window["whole_band"]["receivers"][y]["colour_minus_weak"]
        signal = window["receivers"][y]["colour_minus_weak"]
        assert broad.low <= signal.low <= signal.high <= broad.high
        assert signal.low > .00022 or signal.high < -.00022
        if y == 768:
            assert broad.low < 0 < broad.high
            assert signal.high < .00219
    setup = out["setup"]
    assert setup["missed_band_after_success"] < .001832
    cost = setup["four_minus_three_half_pairs"]
    assert 11.99998 < cost.low < 12 < cost.high < 12.006


def test_second_schedule_and_changed_charged_law():
    g = load_sphere(1)
    t = hopping(g)
    routes = wiring(g, t)
    schedule = Schedule((.0106, .0076, .009), (5.79, 10.1, 4.12))
    reports = emit(routes, {"weak": 12., "colour": 8.}, schedule)
    found = compare(reports, outward(t, 0), 2e-10)
    for p, dt in zip(reports.crossings, schedule.delays, strict=True):
        cover = durations(routes[p.source][p.receiver], found["local"][0]["tag"],
                          p.read.centre, 2e-10)
        assert any(w.low <= dt <= w.high for w in cover)
    # Split the weak exchange on the same flat experiment. Hold the neutral
    # pilot fixed. A charge assignment alone would miss this change.
    modified = routes[0][0].counts(11.9, schedule.ticks[0]*np.arange(1, 30, 2))[0][:, 1]
    local = dict(reports.local)
    local[0] = dict(local[0], weak=modified)
    with pytest.raises(ValueError, match="Incompatible"):
        compare(replace(reports, local=local), outward(t, 0), 2e-10)


def test_deficit_against_independent_full_band_propagation():
    g = load_sphere(1)
    t = hopping(g)
    result = calculate(1)
    for label in ("colour", "weak"):
        block = Law().matter(t, label, [2]*g["n"]).toarray()
        eig, states = np.linalg.eigh(block)
        filled = states[:, eig < 0]
        # Averaging the four Y preparations gives the local identity.
        source = filled[[0, 1, t.shape[0], t.shape[0]+1]].conj().T
        for j in (0, 2):
            dt = Schedule().delays[j]
            packet = filled @ (np.exp(-1j*dt*eig[eig < 0])[:, None]*source)
            p = result["appointments"][j]
            y = p["receiver"]
            value = np.sum(abs(packet.reshape(2, -1, 2, 4)[:, y])**2)/2
            band = p["windows"][0]["receivers"][y][label]["later"]
            assert band.low <= value <= band.high


def test_curved_return_even_with_resonant_high_flat_lines():
    rng = np.random.default_rng(72684)
    a = np.diag([0., .3, 19.])
    c = np.diag([15., 19., 20., 28.])
    v = rng.normal(size=(4, 3))+1j*rng.normal(size=(4, 3))
    v *= .008/np.linalg.norm(v, 2)
    h = np.block([[a, v.conj().T], [v, c]])
    actual = np.r_[np.sqrt(1-.02**2)*np.array([1., 1j])/sqrt(2), .02, np.zeros(4)]
    for dt in (.01, .5, 6., 12.):
        ref = expm(-1j*dt*a) @ actual[:3]
        observed = expm(-1j*dt*h) @ actual
        # Maximize over all [0,4] detectors commuting with the flat projection.
        diff = np.outer(observed[:3], observed[:3].conj())-np.outer(ref, ref.conj())
        worst = 2*(np.linalg.norm(diff, ord="nuc")+np.linalg.norm(observed[3:])**2)
        assert 0 < worst <= curved_error(14.7, .008, .02, dt)
    with pytest.raises(ValueError):
        curved_error(0., .008, .02, 1.)
