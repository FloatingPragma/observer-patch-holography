"""A pair can pass where no exact single transfer exists."""

from math import pi

import numpy as np
import pytest
import sympy as sp

from ..two_lane import counts
from . import battery, frame, resonance


def test_common_gaps():
    x = sp.Symbol("x")
    path = resonance.path(3)
    assert resonance.common(path, 4) == x*(x-1)*(x+1)
    assert resonance.common(path, 6) == (x-1)*(x+1)
    double = resonance.common(path, 6, 2)
    assert double.subs(x, sp.Rational(1, 2)) == 0
    assert double.subs(x, -sp.Rational(1, 2)) == 0
    for n in (2, 3, 4, 5):
        common = resonance.common(resonance.path(n), 60)
        assert sp.rem(x*(x-1)*(x+1), common, x) == 0
    with pytest.raises(ValueError):
        resonance.common(path/2, 6)


def test_order_six_keeps_every_spatial_turn():
    m = 1j*frame.LEFT[0]
    u = np.exp(1j*pi/3)*m
    assert np.allclose(np.linalg.matrix_power(u, 6), frame.I)
    assert all(np.allclose(turn @ u, u @ turn) for turn in frame.turns())
    h = frame.G*(7*frame.I+(u+u.conj().T)/2)
    assert np.allclose(np.linalg.eigvalsh(h)/frame.G, [6.5, 6.5, 7.5, 7.5])
    # The invariant pair can take the smaller transition exactly.
    x, y = battery.blank(), battery.promoted()
    cost = battery.two(h)
    assert np.allclose(cost @ x, 13*frame.G*x)
    assert np.allclose(cost @ y, 14*frame.G*y)
    assert np.allclose(battery.PATH @ battery.MODES[1], frame.G*battery.MODES[1])


def test_nonzero_detuning_below_resolution():
    pilot = resonance.almost()
    assert abs(pilot["paid"]-4*np.sin(173*pi/(2*752))**2) < 1e-13
    assert 0 < pilot["missed"] < 1e-12
    assert 1e-7 < abs(pilot["switch"]) < counts.ERROR


def test_electric_midpoint_removes_the_unit_transition():
    t = sp.Symbol("t")
    field = sp.diag(0, 1, 0)
    graph = resonance.path(3)
    assert field*graph != graph*field
    h = graph+t*field
    d = sp.kronecker_product(h, sp.eye(3))-sp.kronecker_product(sp.eye(3), h)
    assert (d-sp.eye(9)).det().factor() == -t*(t+2)*(t**2+2*t+8)
