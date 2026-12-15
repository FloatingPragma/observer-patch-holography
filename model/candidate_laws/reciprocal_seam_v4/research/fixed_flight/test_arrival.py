"""Verify the fourth-link comparisons including the many-stock coincidence law."""

import json
from math import sqrt

import numpy as np
import pytest

from ..port_crossings import transport
from ..port_crossings.tree import Tree
from ..port_motion import ports
from . import arrival, circuit, training, turns


def test_arriving_colour_and_bearings():
    result = arrival.run()
    json.dumps(result, allow_nan=False)
    n = ports.bearings()
    for row in result["rows"]:
        p, e = (row["excess"][key] for key in ("value", "radius"))
        assert .133 < p-e < p+e < .135
        lo, hi = row["field"]["charge"]
        assert lo < 6*row["side"]-3 < hi and hi-lo < .15
        for obs, weight in zip(row["bearings"], (1+n @ n[0])/12, strict=True):
            assert abs(obs["value"]-p*weight) <= obs["radius"]+e*weight+1e-5
        for trial, bright in zip(row["orders"], (0, 1, 0, 1, 1), strict=True):
            assert abs(trial[bright]["value"]-p) < e+trial[bright]["radius"]
            assert abs(trial[1-bright]["value"]) <= trial[1-bright]["radius"]
        even, flipped = row["exchange"]
        assert abs(even["value"]) < even["radius"]
        assert abs(flipped["value"]-p*p/144) < flipped["radius"]
        assert even["value"]+even["radius"] < flipped["value"]-flipped["radius"]


@pytest.mark.parametrize("charge", [-3, 3])
def test_angular_group(charge):
    r = turns.census(charge)
    assert r["paired"] == dict(size=120, bearings=60, longest=2, powers=[
        [1, 0, 1], [1, 10, 1], [2, 10, 30], [3, 0, 20], [3, 10, 20],
        [5, 0, 24], [5, 10, 24]])
    assert r["all"]["size"] == 240
    assert [s for n, s, _ in r["all"]["powers"] if n == 1] == [0, 5, 10, 15]
    # Compare every half turn with the actual complex port operations, without a gauge.
    links = ports.links(charge)
    gates = transport.turns(links)
    values, vectors = np.linalg.eigh(links)
    assert values[-2]-values[-3] > 3
    basis = vectors[:, -2:]
    for frame in transport.frames():
        p, q, r = (gates[x][:12, :12] for x in frame)
        assert np.linalg.norm(abs(p @ q)-abs(r)) < 1e-11
        assert np.linalg.norm(p @ q @ p @ q+np.eye(12)) < 1e-11
        assert np.linalg.norm(r @ r-np.eye(12)) < 1e-11
        for gate in (p, q, r):
            small = basis.conj().T @ gate @ basis
            assert np.linalg.norm(gate @ basis-basis @ small) < 1e-11
            assert abs(np.linalg.det(small)+1) < 1e-11


def marginal(a, x):
    """Two recorded seats. Rebuild the vacuum, one-stock and double probabilities."""
    both = (np.linalg.det(a+x)-np.linalg.det(x)).real
    rho = np.zeros((4, 4), complex)
    rho[0, 0] = 1-np.trace(a+x)+both
    rho[1:3, 1:3] = a+x-both*np.eye(2)
    rho[3, 3] = both
    assert abs(np.trace(rho)-1) < 1e-10
    assert np.min(np.linalg.eigvalsh(rho)) >= -1e-10
    return rho


def junction(charge, *, signs):
    """All sixteen local words, with a routed move between the two detector pairs."""
    tree = Tree(4, charge)
    u = np.eye(16)
    for i in range(2):
        j = i+2
        for w in range(16):
            if w & (1 << i) and not w & (1 << j):
                v, s = tree.transfer(w, i, j)
                if not signs:
                    s = 1
                u[[w, v]] = np.array([[1., s], [-s, 1.]]) @ u[[w, v]]/sqrt(2)
    assert np.linalg.norm(u @ u.T-np.eye(16)) < 1e-12
    return u


def test_coincidences_with_explicit_vacancy_routes():
    for side, y, _ in training.source():
        a, x = arrival.receiver(circuit.Release(circuit.route(side)), y)
        read = np.hstack((np.eye(12), np.eye(12)))[[0, 3]]
        read = np.array([[1., 1.], [1., -1.]]) @ read/2
        a, x = read @ a @ read.T, read @ x @ read.T
        for signs in (True, False):
            u = junction(6*side-3, signs=signs)
            changes = []
            for phase in (1, -1):
                turn = np.diag([1, phase])
                b, z = turn @ a @ turn, turn @ x @ turn
                change = 0.
                for i in (0, 1):
                    for j in (0, 1):
                        rho = np.kron(marginal(b, j*z), marginal(a, i*x))
                        rate = float(np.diag(u @ rho @ u.T)[3::4].real.sum())
                        if signs:
                            assert abs(rate-arrival.both(a, b, i*x, j*z)) < 1e-12
                        change += (-1)**(i+j)*rate
                changes.append(change)
            assert abs(changes[0 if signs else 1]) < 1e-10
            assert changes[1 if signs else 0] > .00012
