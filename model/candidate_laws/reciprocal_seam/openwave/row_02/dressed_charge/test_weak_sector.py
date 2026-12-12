"""Cross-check the ten-exchange translation and the response from full oscillators."""

import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_sector as w


def bare():
    # Coordinates of Bernhard's oscillator, before removing its mixed term.
    a = np.diag(np.sqrt(np.arange(1, 80)), 1)
    y = 3/6**.25*(a+a.T)
    p = -3j*6**.25*(a-a.T)
    e, b = 3*y@y, p@p/2
    step = expm(-1j*b/54)@expm(-1j*e/54)
    kick = expm(-1j*p/36)
    _, v = np.linalg.eigh(e+b-(p@y+y@p)/2)
    return step, kick, v, p


def test_transfer_both_ways_on_nonvacuum_states():
    assert w.source()["sites"][2] == 1553777122
    step, kick, v, _ = bare()
    # Test the relative propagator on eight independent field inputs.
    def route(u):
        three = np.linalg.matrix_power(u, 3)
        back = np.linalg.matrix_power(u.conj().T, 4)
        return three@step@back@step@three

    f, b = route(kick), route(kick.conj().T)
    np.testing.assert_allclose(f@v[:, :8], b@v[:, :8], atol=2e-10, rtol=0)
    # Bare translation of the charge by two leaves a measurable displacement.
    assert abs(np.vdot(v[:, 0], kick@kick@v[:, 0])) < .97
    for p in (0., pi/3, -pi/3):
        x = w.prepare(1., p)["vector"]
        assert abs(w.translation(x, p)-np.exp(-2j*p)) < 1e-13


def test_controlled_routes_and_projection():
    step, kick, v, _ = bare()
    ground = v[:, 0]
    phase = np.vdot(ground, step@ground)
    columns = w.columns()
    for parity in (0, 1):
        exact = []
        for n in range(16):
            u = np.linalg.matrix_power(step/phase, n)@kick@ground
            if parity == 0:
                u = kick.conj().T@u
                # D(-z) D(z exp(-in theta)) has the following scalar phase.
                u *= np.exp(1j*w.Z**2*np.sin(n*w.NU/3))
            exact.append(u)
        a = np.stack(exact, axis=1)
        b = columns[parity]
        np.testing.assert_allclose(a.conj().T@a, b.conj().T@b, rtol=0, atol=1e-12)


def direct(gain):
    _, kick, v, p = bare()
    # Read the oscillator generator independently from the conserved form
    # and principal turn. Keep a separate copy at all six locations.
    zero = v[:, 0]
    assert abs(np.vdot(zero, p@zero)) < 1e-12
    n = 24
    cut = v[:, :n]
    shift = np.kron(np.roll(np.eye(6), 1, axis=0), cut.conj().T@kick@cut)
    energy = np.tile(np.arange(n)*3*np.arccos(2/3), 6)
    energy += np.repeat(np.array([42, 51]*3)/216, n)+gain
    h = np.diag(energy)-gain*(shift+shift.conj().T)/2
    j = .5j*gain*(shift-shift.conj().T)
    energies, states = np.linalg.eigh(h)
    x = states[:, 0]
    weights = abs(states[:, 1:].conj().T@j@x)**2
    diff = energies[1:]-energies[0]
    # The first charged excitation need not be the first CURRENT excitation.
    assert diff[0] < 1 and np.sum(weights[diff < 2]) < 1e-20
    stiffness = gain*np.vdot(x, shift@x).real-2*np.sum(weights/diff)
    # Opposite labels are degenerate in energy. Diagonalize translation
    # inside that doublet before testing their velocities.
    pair = states[:, 1:3]
    assert abs(energies[1]-energies[2]) < 1e-11
    translation = pair.conj().T@np.roll(pair, 2*n, axis=0)
    _, vectors = np.linalg.eigh((translation-translation.conj().T)/(2j))
    currents = np.diag((pair@vectors).conj().T@j@(pair@vectors)).real
    assert min(currents) < 0 < max(currents)
    return 1/stiffness, sum(weights)/gain**2, weights@diff/gain**2, diff[0], max(currents)


@pytest.mark.parametrize("gain", [1., .5])
def test_passive_spectrum_and_moving_charges(gain):
    bank = w.acquire(gain)
    report = w.infer(bank)
    mass, variance, first, kinetic, speed = direct(gain)
    for name, value in (("inertia", mass), ("normalized_variance", variance),
                        ("normalized_first", first), ("rest_current_per_gain", 0.)):
        low, high = report[name]
        assert low < value < high
    assert report["instant"][1] < report["inertia"][0]
    for moving in report["travelling"]:
        a, b = moving["speed"]
        assert a < speed < b
        for label in ("kinetic", "held"):
            a, b = moving[label]
            assert a < kinetic < b
        assert moving["required_inertia"][1] < report["instant"][0]
    bank["moving"][0]["transport"] = bank["rest"]["transport"]
    with pytest.raises(ValueError):
        w.infer(bank)


def test_positive_shell_and_count_controls():
    m, c = 1.7, 1.3
    p = pi/3
    energy = np.hypot(m*c*c, p*c)
    k, v = energy-m*c*c, p*c*c/energy
    lo, hi = w.shell(p, [v-1e-6, v+1e-6], [k-1e-6, k+1e-6])
    assert lo < m < hi
    with pytest.raises(ValueError):
        w.decode([0, 10, 5])
    with pytest.raises(ValueError):
        w.label(dict(transport=[[0, w.ATTEMPTS//2, w.ATTEMPTS//2]]*2))


def test_raw_receipt_without_wave_functions():
    data = json.loads((w.HERE/"weak_sector.json").read_bytes())
    assert data["source"] == w.source() and data["trials"] == w.ATTEMPTS
    for name in ("unit", "half"):
        panel = data[name]
        report = w.infer(panel["records"])
        np.testing.assert_allclose(report["inertia"], panel["result"]["inertia"],
                                   rtol=0, atol=1e-12)
        for arm in report["travelling"]:
            assert arm["required_inertia"][1] < report["inertia"][0]
            assert arm["kinetic"][0] < arm["held"][0] < arm["held"][1] < arm["kinetic"][1]
