"""Check both turn counts, damaged clocks and the two-level compression."""

from dataclasses import asdict, replace
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ......wilson.geometry import load_sphere
from ......reader import Band
from .....law import Law, hopping
from ...law import Repair
from ...order import WEAK
from ...settling.contact import polar
from ...settling.words import FULL, STRENGTH, carrier
from ..apparatus import envelopes
from .hands import ERROR, calibrate, choices, elapsed, instrument, readings, separation, witnesses
from .operator import layout
from .timed import comparison


def test_precession_against_full_determinants():
    net = carrier(1)
    n = len(net.neighbours)
    patch = layout(net)
    t = hopping(load_sphere(1))
    sites = np.arange(n).repeat(2)
    g = np.eye(n)
    g[np.arange(n)[:, None], net.neighbours] = 1/3
    split = (1+g[sites[:, None], sites])/2
    for sign in (-1, 1):
        repair = Repair()
        final = (polar(sign, 3),)*n
        for x, i in witnesses(net, patch):
            matter = Law().matter(t, "weak" if i == 8 else "colour", np.full(n, 3*sign))
            basis = np.vstack((np.eye(2*n), -sign*np.eye(2*n)))/np.sqrt(2.)
            flip = basis[:, 2*x].copy()
            flip[2*n:] *= -1

            def energy(a, b):
                held = basis.copy()
                held[:, 2*x] = a*basis[:, 2*x]+b*flip
                k = held.T @ (matter @ held)
                other = 3*(FULL-2*STRENGTH[i])
                trace = k.diagonal().real.reshape(n, 2).sum(axis=1)-other
                exchange = (abs(k)**2*split).sum()
                return trace.sum()-repair.coupling/2*(trace @ g @ trace-exchange)

            p, q = energy(1, 0), energy(0, 1)
            w = energy(2**-.5, 2**-.5)-(p+q)/2
            block = np.array([[0, w], [w, q-p]])
            for delay in (.123, 2.135):
                a, b = expm(-1j*delay*block) @ np.array([1., 1j])/np.sqrt(2.)
                z = 2*a.conjugate()*b
                obs = readings(net, final, repair, x, i, delay)
                np.testing.assert_allclose(obs, (z.imag, z.real), rtol=0., atol=1e-9)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_hidden_exposure(level):
    net = carrier(level)
    for r, repair in ((2, WEAK), (3, Repair())):
        final = (polar(1, r),)*len(net.neighbours)
        for end, delay in ((0, 1.87), (2, 2.05)):
            trial = comparison(net, final, repair, end=end, exposure=delay, verbose=True)
            json.dumps(trial, default=asdict, allow_nan=False)
            assert all(x["turns"] > 10 for x in trial["witnesses"])
            assert trial["bound"]["duration_width"] < .00037
            assert trial["bound"]["minimum_margin"] > .009
            assert trial["decision"]["margin"] > .08


def test_every_turn_and_alias_controls():
    net = carrier(4)
    patch = layout(net)
    final = (polar(1, 3),)*len(net.neighbours)
    hands = []
    for x, i in witnesses(net, patch):
        data = instrument(net, final, Repair(), x, i, .011)
        hands.append(calibrate(envelopes(data)))
    for duration in np.linspace(0, 2.5, 160):
        intervals = []
        for j, ((x, i), hand) in enumerate(zip(witnesses(net, patch), hands, strict=True)):
            t = duration/(.5+3*FULL/256)
            y, u = readings(net, final, Repair(), x, i, t)
            err = (-1)**j*ERROR
            pair = np.clip((y+err, u-err), -1., 1.)
            intervals.append(choices(hand, pair, ERROR+1e-9))
        result = elapsed(*intervals)
        assert result.low <= duration <= result.high
    with pytest.raises(ValueError):
        elapsed(intervals[0], intervals[0])
    with pytest.raises(ValueError):
        choices(hands[0], (0., 0.), ERROR)
    with pytest.raises(ValueError):
        separation(hands[0], replace(hands[1], speed=hands[0].speed.scale(.5)), ERROR)
    with pytest.raises(ValueError):
        elapsed([Band(.01, .02)], [Band(.04, .05)])
