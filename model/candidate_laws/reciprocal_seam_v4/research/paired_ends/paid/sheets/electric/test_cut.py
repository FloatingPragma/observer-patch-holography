"""Replay both ends by disjoint two-seat rotations and by antisymmetric lifting."""

from itertools import combinations
from math import cos, hypot, pi, sin

import numpy as np
from scipy.linalg import expm

from . import cut


def direct(pairs, first, flat, corrected):
    """Build the matching from the two ordered positions, with no flux input."""
    result = np.zeros((66, 66), complex)
    g = pi/4
    for column, (x, y) in enumerate(pairs):
        phase = (11 if flat else 11+x-y)/12
        if corrected and x % 2 == first and y == x+1:
            phase += 2*g
        branches = {(x, y): np.exp(-1j*phase)}
        for index, j in enumerate((x, y)):
            step = 1 if j % 2 == first else -1
            if j+step in (x, y) or not 0 <= j+step <= 11:
                continue
            delta = 0 if flat else step*(1-2*index)/24
            omega = hypot(g, delta)
            rotation = np.exp(-1j*(g+delta))
            stay = rotation*(cos(omega)+1j*delta*sin(omega)/omega)
            hop = rotation*(1j*g*sin(omega)/omega)
            for pair, amplitude in list(branches.items()):
                moved = list(pair)
                moved[index] += step
                branches[pair] = amplitude*stay
                branches[tuple(moved)] = amplitude*hop
        for pair, value in branches.items():
            result[pairs.index(pair), column] = value
    return result


def test_free_control_is_the_exterior_square():
    sector, pairs, _ = cut.wiring()
    for parity, layer in enumerate(sector.layers):
        h = np.zeros((12, 12))
        for i in range(parity, 11, 2):
            h[i:i+2, i:i+2] += (pi/4)*np.array([[1, -1], [-1, 1]])
        u = expm(-1j*h)
        i, j = np.array(pairs).T
        lifted = (u[i[:, None], i]*u[j[:, None], j]
                  - u[i[:, None], j]*u[j[:, None], i])
        np.testing.assert_allclose(cut.visit(sector, layer, True, True),
                                   lifted*np.exp(-11j/12), atol=2e-14, rtol=0)


def test_all_placements_and_two_pulse_interference():
    sector, pairs, loops = cut.wiring()
    assert cut.pair_kick.c.waves.step.PIN == (
        "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6")
    assert set(pairs) == set(combinations(range(12), 2))
    assert {route[0][0] for route in loops.values()} == {2967, 2989}
    for flat, corrected, spread in ((False, False, .12146095), (True, False, .25),
                                     (False, True, .09945442), (True, True, 0.)):
        move, wait = [direct(pairs, i, flat, corrected) for i in (0, 1)]
        for layer, actual in zip(sector.layers, (move, wait)):
            np.testing.assert_allclose(actual, cut.visit(sector, layer, flat, corrected),
                                       atol=2e-14, rtol=0)
        for edge, (_, frozen) in loops.items():
            end, data = cut.measure(sector, pairs, edge, frozen, flat, corrected)
            at = cut.pair_kick.PATH.index(end)
            right = np.array([at in pair for pair in pairs])
            assert max(row["error"] for row in data) < 1e-12
            assert data[0]["spread"] < 1e-12
            assert abs(data[1]["spread"]-spread) < 1e-8
            for n, row in enumerate(data, 1):
                u = np.linalg.matrix_power(move @ wait, n)
                probabilities = right @ abs(u)**2
                a, b, c, d = (probabilities[pairs.index(pair)] for pair in row["witness"])
                assert abs(a+b-c-d-row["spread"]) < 1e-12
                if flat and corrected:
                    assert row["spread"] < 1e-12
