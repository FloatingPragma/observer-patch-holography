"""Local tests plus an authenticated active trigger on the first small sphere."""

from itertools import product

import numpy as np
import pytest

from . import active as a


def test_all_contact_words_and_reset():
    # Superset of allowed words. A change followed by its reversal still triggers.
    for n, x, y, z in product(range(3), repeat=4):
        for axis in [0, 1]:
            inp = a.V[n] @ np.array([1, np.exp(-2j * a.THETA)]) / np.sqrt(2)
            outcomes = a.write(a.ray(inp), n, [x, y, z], axis)
            if n == x == y == z:
                assert outcomes[0][0] == 0
                a.same(outcomes[0][1], a.ray(a.U @ inp))
            else:
                mean = np.cos(3 * a.THETA + axis * np.pi / 2)
                assert [s for s, rho in outcomes] == [1, -1]
                for sign, rho in outcomes:
                    a.same(rho, (1 + sign * mean) / 2 * a.ray(a.PLUS[z]))
    with pytest.raises(ValueError):
        a.write(a.ray(a.PLUS[1]), 1, [], 1, program=[np.zeros(12)])


def test_five_levels_and_seal():
    assert np.linalg.matrix_rank(a.V.transpose(1, 0, 2).reshape(5, 6)) == 5
    for n in range(3):
        for m in range(3):
            a.same(a.R[m, n].conj().T @ a.R[m, n], a.EYE)
            a.same(a.R[m, n] @ a.V[n], a.V[m])
        for ket in a.EYE:
            outcomes = a.write(a.ray(ket), n, [], 1, seal=True)
            a.same(sum(rho for sign, rho in outcomes), a.ray(a.PLUS[n]))
    ref = np.array([3, 3, 3, 1, 1]) / 11
    u = np.diag(ref ** (1j * a.versions.DU))
    a.same(a.U / a.U[0, 0], u / u[0, 0])


def test_all_settings_and_controls():
    assert a.gauge._algebra()["inner_rotations"] == 60
    assert a.certain()["matrix_units"] == 177
    assert a.replay(0)["reads"] == 57
    panel = a.calibrate()
    assert panel["lower_95"] > 0
    assert panel["muted_estimated_min_singular"] < panel["error_bound_95"]
    assert (
        panel["omit_transport_plus"]
        < 0.1
        < panel["native_plus"]
        < panel["omit_clock_plus"]
    )
