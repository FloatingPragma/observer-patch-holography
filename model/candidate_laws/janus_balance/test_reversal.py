"""An unbiased joint reference is even on the probe. Selection breaks the symmetry."""

import json
from math import acos, atanh, log, sqrt
from pathlib import Path

import pytest
import sympy as sp

from ..janus import network
from . import joint, menu, reversal_trial, six
from .exact import Q, ROOT


def test_read_controls():
    # The opening turn has a uniform mean over fresh independent inputs.
    ports = network.ports
    for t in joint.TURNS:
        assert sum(1-menu.dot(p, t[q]) for p in ports for q in ports) == 144
    for k in ports:
        for i in ports:
            assert sum(six.contrast(t[k], i, ()) for t in joint.TURNS) == 0
            assert six.contrast(k, i, ()) == menu.dot(k, i)
    for d in (-1, 1):
        for v in ports:
            y = sum(six.contrast(network.pole(k, d), v, ()) for k in (4, 5))/2
            assert y == d*(menu.dot(4, v)+menu.dot(5, v))/2
            if v in (4, 5):
                assert y == d*(1+ROOT/5)/2
            if v in (0, 1):
                assert y == 0


def test_involution():
    # Antiunitary spin flip on the entire operator basis, including the imaginary Pauli.
    y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    basis = (sp.eye(2), sp.Matrix([[0, 1], [1, 0]]), y, sp.diag(1, -1))
    u = sp.kronecker_product(y, y)
    for i, x in enumerate(basis):
        for j, z in enumerate(basis):
            matrix = sp.kronecker_product(x, z)
            sign = -1 if bool(i) != bool(j) else 1
            assert u*matrix.conjugate()*u.H == sign*matrix


def test_every_proposed_question():
    g = menu.dot(0, 1)
    assert g == menu.dot(4, 5) == ROOT/5
    for v in network.ports:
        for p in network.ports:
            for a, b in ((0, 1), (1, 0)):
                # Direct composition of the two half turns on the second request.
                y = 2*g*menu.dot(a, v)-menu.dot(b, v)
                z = 2*menu.dot(p, b)*y-2*menu.dot(p, a)*menu.dot(a, v)+menu.dot(p, v)
                assert six.contrast(p, v, (a, b)) == z
    assert six.contrast(1, 0, (0, 1)) == g
    assert six.contrast(1, 0, (1, 0)) == 4*g*g*g-3*g
    for word in ((0, 1), (1, 0)):
        assert six.contrast(0, 0, word) == -Q(3)/5


def intervals(row):
    for minus, plus in row["signs"]:
        mean = (plus-minus)/(plus+minus)
        radius = sqrt(2*log(640)/(plus+minus))
        yield max(-1, mean-radius), min(1, mean+radius)


def predictions(bounds):
    low, high = (2*s-1 for s in bounds)
    assert 0 < low < 0.5 < high < 1
    control = (2*low**2-1, 2*high**2-1)
    reverse = (-1, max(4*g**3-3*g for g in (low, high)))
    step = [acos(2*g*g-1)/(2*atanh(sqrt((1+g)/2))) for g in (high, low)]
    return (control, control, (low, high), reverse), step


@pytest.mark.parametrize("level", [0, 1])
def test_books(level):
    observed = []
    for probe, name in enumerate(("reference_signs", "probe_signs")):
        data = json.loads(Path(__file__).with_name(name+".json").read_text(encoding="utf-8"))
        row = reversal_trial.collect(level, bool(probe))
        assert len(data) == 2 and row == data[level]
        observed.append(list(intervals(row)))
    reference, probe = observed
    g = 1/sqrt(5)
    s = (1+g)/2
    for expected, (low, high) in zip((0, 0, s, 0), reference, strict=True):
        assert low <= expected <= high
    forecast, step = predictions(reference[2])
    assert step[0] <= acos(-3/5)/(2*atanh(sqrt(s))) <= step[1]
    for expected, (low, high), (a, b) in zip(
        (-3/5, -3/5, g, 4*g**3-3*g), probe, forecast, strict=True
    ):
        assert max(low, a) <= expected <= min(high, b)
    assert probe[2][0] > probe[3][1]
