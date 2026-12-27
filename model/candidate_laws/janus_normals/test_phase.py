from itertools import product
from math import acos, isclose

import numpy as np
import pytest

from . import law, paired, phase, settings, trial


@pytest.mark.parametrize("i,j", [(0,1), (0,law.network.opp[1]), (7,11)])
def test_rotation_difference_on_the_native_questions(i,j):
    # Independently integrate two arbitrary rotations through both fresh probes.
    p, v = law.V[[i,j]]
    assert abs(p@v) < .9
    for first, second in [(0.,0.),(.36,.36),(-.95,.4),(.1,-2.14)]:
        def rotate(x, angle):
            along = (x@p)*p
            return along + np.cos(angle)*(x-along) + np.sin(angle)*np.cross(x,p)
        u = rotate(v, first)
        value = 0j
        for q, t in product(law.PORTS, repeat=2):
            axis = law.V[q]
            response = (axis@u)*rotate(axis, second)
            value += phase.statistic(i,j,q,t)*(1+response@law.V[t])/144
        assert abs(value - phase.SCALE*np.exp(1j*(second-first))) < 1e-13


@pytest.mark.parametrize("hand", trial.HANDS)
def test_equal_angle_rival_reproduces_endpoints(hand):
    z = complex(.5,hand*paired.C)
    r = abs(z)
    phi, spread = np.angle(z), acos((r-1)/2)
    angles = phi + np.array([-spread,0,spread])
    weights = np.array([1-r,1+r,1-r])/(3-r)
    assert np.min(weights) > 0 and isclose(sum(weights),1.)
    for n in (1,2):
        assert abs(weights@np.exp(1j*n*angles) - z**n) < 1e-13
    # Compare the paired service to averaging the settings directly.
    for j in (1,law.network.opp[1]):
        p,v = law.V[[0,j]]
        u = settings.transfer(p,v,hand)
        value = 0j
        for q,t in product(law.PORTS, repeat=2):
            direction = law.V[q]
            mean = settings.transfer(p, direction*(direction@u), hand)
            value += phase.statistic(0,j,q,t)*(1+mean@law.V[t])/144
        assert abs(value - phase.SCALE*r*r) < 1e-13


def test_fresh_comparisons():
    for j, (h, entry) in enumerate(zip(trial.HANDS,phase.records(),strict=True)):
        assert entry["hand"] == h and entry["first"] == 50000000+4000*j
        n, mean, width, target, floor = phase.scores(entry)
        assert n + entry["unused"] == 24*3072
        assert abs(mean.real-target) < width and abs(mean.imag) < width
        assert mean.real+width < phase.SCALE and floor > 0
