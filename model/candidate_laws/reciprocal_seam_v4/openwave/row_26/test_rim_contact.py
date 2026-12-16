"""One fresh 12–16 contact with names carried over from the two pulse trials."""

from itertools import product
from math import cos, pi, sin

import numpy as np

from ... import dynamics, source
from . import single_stop as solo

X = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
TWO = np.diag([0, 1, 0])
ID = np.eye(3)


def tap(shift, stop):
    idx, g = solo.d.source(1 / 80, ((shift, 1),))
    packet = solo.packet(idx, g, stop)
    c = 1 / (1 + np.vdot(packet, packet).real)
    row = packet[solo.d.TAP]
    return c * np.vdot(row, row).real


def bridge():
    """Assemble the actual ordered turn from each launch on the enrolled link."""
    contact = source.check_chart()["contacts"][0]
    assert contact == {"edge": [16, 12], "priority": 6}
    # Sector sorts its words by owner, so the first factor is 12.
    words = list(product(range(1, 4), repeat=2))
    turn = np.zeros((9, 9), complex)
    cost = np.zeros((9, 9))
    for j, (a, b) in enumerate(words):
        trial = dynamics.Sector([contact["edge"]], {12: a, 16: b}, [0])
        assert trial.exterior == (1, 1)
        indices = [words.index(w) for w in trial.words]
        turn[indices, j] = trial.evolve(1)
        cost[indices, j] = trial.hamiltonian[:, 0]
    return turn, cost


def same_name():
    """Common random basis, then the indicator for equal names."""
    omega = np.exp(2j * pi / 3)
    i, j = np.indices((3, 3))
    bases = [ID] + [omega ** (k * i**2 + i * j) / np.sqrt(3) for k in range(3)]
    effect = np.zeros((9, 9), complex)
    for basis in bases:
        for ket in basis.T:
            v = np.kron(ket, ket)
            effect += np.outer(v, v.conj()) / 4
    return effect


def test_shared_price_and_signed_transfer():
    p = tap(0, 360)
    delayed = tap(6, 360)
    assert abs(p - 0.01889266610515) < 1e-12
    assert abs(delayed - 0.01614674616005) < 1e-12
    assert abs(p - tap(6, 366)) < 1e-13
    turn, cost = bridge()
    g = dynamics.RATE
    assert abs(g - pi / 4) < 1e-14
    match = same_name()
    assert np.allclose(cost, g * (2 * np.eye(9) - 4 * match), atol=1e-13, rtol=0)
    readings = np.array(
        [np.kron(a, b) for a, b in ((X, ID), (ID, X), (TWO, ID), (ID, TWO))]
    )
    reports = {}
    for q, k in product((p, delayed), range(-3, 4)):
        angle = k * pi / 4
        rotation = ID + (cos(angle / 2) - 1) * (X @ X) + 1j * sin(angle / 2) * X
        delta = np.zeros(5)
        for a, b, sign in ((p, q, 1), (p, 0, -1), (0, q, -1), (0, 0, 1)):
            left = np.diag([1 - a, a, 0])
            right = rotation @ np.diag([1 - b, b, 0]) @ rotation.conj().T
            before = np.kron(left, right)
            after = turn @ before @ turn.conj().T
            match_rate = np.trace(after @ match).real
            price = g * (2 - 4 * match_rate)
            assert abs(price - np.trace(before @ cost)) < 1e-13
            change = np.trace(readings @ (after - before), axis1=1, axis2=2).real
            assert np.max(abs(change[::2] + change[1::2])) < 1e-13
            if angle == 0:
                assert abs(change[2] - (b - a) / 2) < 1e-13
            delta += sign * np.r_[price, change]
        target = -2 * p * q * np.array([g * cos(angle), sin(angle), -sin(angle), 0, 0])
        assert np.allclose(delta, target, atol=1e-13, rtol=0)
        reports[q, k] = delta
    # Separate settings for the price slope and the received polarization.
    for q, k in product((p, delayed), (-1, 0, 1)):
        slope = (reports[q, k + 2][0] - reports[q, k - 2][0]) / 2
        assert abs(slope + g * reports[q, k][1]) < 1e-13
