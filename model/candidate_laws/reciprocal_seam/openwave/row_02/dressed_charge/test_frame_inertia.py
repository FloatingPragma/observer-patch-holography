"""Audit the electrode tour, observer current and all nine outgoing lines."""

from fractions import Fraction as F
from math import atan2, cos, hypot, pi, sin, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    frame_inertia as scale, frame_turns,
)


@pytest.mark.parametrize("slot,position", ((0, 2), (29, 6)))
def test_parallel_tour(slot, position):
    # Recompute the simultaneous writes on the entire connected tree.
    arms = scale.arms
    word, field = (x.copy() for x in arms.basis(slot))
    path = arms.support()[slot]
    for j in range(position):
        arms.book(word, field, path[j], path[j+1])
    before = word.copy(), field.copy()
    initial = sum(x*x for x in field.values())
    cycle = list(zip(*(list(zip(p, p[1:])) for p in arms.support()), strict=True))
    for j in range(8):
        forward = list(zip(*(scale.schedule(k, j) for k in range(30)), strict=True))
        total = 0
        for turn in range(9):
            total += sum(x*x for x in field.values())
            for i, step in enumerate(forward+forward[::-1]+cycle, 1):
                assert len(set(sum(step, ()))) == 60
                for a, b in step:
                    arms.book(word, field, a, b)
                value = sum(x*x for x in field.values())
                total += value
                if not turn and i == len(forward):
                    assert value-initial == scale.pulse()[j, position, 1]
        assert total == scale.pulse()[j, :, 0].sum()
        assert (word, field) == before


def test_kick_preserves_the_whole_frame():
    phase, success = scale.kick(scale.DUTY)
    d = 31/32+np.exp(1j/36)/32
    assert abs(success-abs(d)**16) < 1e-14
    assert abs(phase-2*np.angle(d)) < 1e-14
    assert 0 < 4*phase < 1/144
    p = frame_turns.projector()
    cc = np.kron(p, np.eye(9))
    for n in (1, 2, 4):
        effect = np.tile((success**.5*np.exp(1j*phase*scale.X))**n, 30)
        np.testing.assert_allclose(effect[:, None]*cc, cc*effect, atol=1e-12)
    # Omitting the midpoint phase can mark the charge position.
    raw = np.prod(31/32+np.exp(-1j*scale.pulse()[:, :, 1]/108)/32, axis=0)
    assert np.ptp(abs(raw)**2) > 1e-4


@pytest.mark.parametrize("duty,n", ((1., 1), (1/32, 1), (1/32, 2), (1/32, 4)))
def test_all_nine_work_lines(duty, n):
    m, c = 1/24, 2/sqrt(5)
    result = scale.reading(duty, n)
    q = result["phase"]
    g = c*sin(q)
    angle = atan2(g, m)/2
    a, b = cos(angle), sin(angle)
    e, o = scale.profiles(q).T
    h = scale.readers()[0]
    values, modes = np.linalg.eigh(h)
    weights = abs(modes.T @ (a*e+b*o))**2
    assert abs(weights[4]-result["stationary"]) < 1e-13
    for k in range(1, 5):
        d = cos(k*pi/10)
        pair = hypot(d, m)
        root = np.sin(k*pi*np.arange(1, 10)/10)
        root[1::2] = 0
        overlap = abs(root @ e)**2/(root @ root)
        weight = a*a + (b*d/g)**2
        diff = (m*(a*a-(b*d/g)**2)+2*a*b*d*d/g)/pair
        assert abs(weights[k-1]-overlap*(weight-diff)/2) < 1e-12
        assert abs(weights[-k]-overlap*(weight+diff)/2) < 1e-12
    assert abs(result["width"]-b*sqrt(1/8-sin(q)**2/20)) < 1e-12
    assert abs(result["speed"]-c*sin(2*angle)*cos(q)) < 1e-12
    if duty < 1:
        assert result["width"] > 50*result["work"]
        for name in ("work_rest", "flow_rest"):
            assert m < result[name] < m+1.4e-6


def test_bare_and_half_angle_controls():
    h = scale.readers()[0]
    for q in (1/576, 1/18, -.03):
        e, _ = scale.profiles(q).T
        w = (h-.25*np.eye(9)) @ e
        assert abs(np.vdot(e, w)) < 1e-14
        assert abs(np.vdot(w, w)-.8*sin(q)**2) < 1e-14
        assert abs(np.vdot(w, (h-.25*np.eye(9)) @ w)/np.vdot(w, w)+1/12) < 1e-12
    keep, mass = scale.bare()
    assert keep > .00246 and abs(mass-1/24) < 1e-12 and scale.resolution() < .000112
    incident = scale.reading(fraction=0)
    assert abs(incident["speed"])+abs(incident["work"]) < 1e-12
    half = scale.reading(fraction=.5)
    assert half["flow_rest"]-half["work_rest"] > .02
    m, q = F(1, 24), F(1, 144)
    k = F(4, 5)*q*q/(2*m)
    assert (m+k)*(1/((1-q*q/6)*(1-q*q/2))-1) < F(14, 10**7)
