"""Direct pulse, swept conservation and independent end-angle comparison."""

import json
import numpy as np
import pytest
from . import work_echo as w
from .history_check import compare

DATA = json.loads(w.OUT.read_bytes())


def sweep(n):
    delta = np.diff(np.eye(n), axis=0)
    a, b = (np.eye(n) - (1 + 1j) * d.T @ d / 2 for d in (delta[1::2], delta[::2]))
    return b @ a


def polynomial(f, d):
    # Build recursively, without binomial coefficients or mode decomposition.
    eye = np.eye(len(f))
    r = (eye - 1j * f) / 2
    total = (2 - np.pi / 2 - np.log(2)) * eye - 2 * (1 - 1j) * f
    term = eye
    for j in range(1, d + 1):
        term = r @ term
        total += 2 * (1 + 1j) * term / j
    return (total + total.conj().T) / 2


def test_launch_contrasts():
    compare(w.read(), DATA)
    for name, row in DATA["pulses"].items():
        n = int(name[-1])
        h = polynomial(sweep(n), w.DEPTH)

        def expense(phi):
            z = w.strain_probe.launch(n, row["pair"], phi)
            return np.vdot(z, h @ z).real

        assert abs(expense(0) - expense(np.pi) - row["work"]) < 1e-12
        assert abs(row["work"] - DATA["modal_prediction"][name]) < 1e-5
        assert row["first_nonzero"] == (2 if name == "remote6" else 1)
    assert DATA["work_gain"] < 38.19 and DATA["work_tail"] < 0.00314
    assert DATA["slope_gain"] < 79.2 and DATA["slope_tail"] < 0.007813


@pytest.mark.parametrize("n", [4, 6, 27])
def test_conserved_currents(n):
    f = sweep(n)
    eye = np.eye(n)
    for depth in [1, 3, 16]:
        h = sum(
            a * np.linalg.matrix_power(f, j)
            for j, a in enumerate(w.coefficients(depth))
        )

        def herm(x):
            return (x + x.conj().T) / 2

        assert np.max(abs(herm(h) - polynomial(f, depth))) < 1e-13
        assert np.max(abs(h @ f - f @ h)) < 1e-13
        prev = 0
        for i in range(n):
            p = np.diag(np.arange(n) <= i)
            flow = herm((p - f.conj().T @ p @ f) @ h)
            energy = herm(np.diag(eye[i]) @ h)
            diff = f.conj().T @ energy @ f - energy
            assert np.max(abs(diff - prev + flow)) < 1e-12
            far = abs(np.arange(n) - i - 0.5) > 2 * depth + 1.5
            assert np.max(abs(flow[far]), initial=0) < 1e-13
            prev = flow
        assert np.max(abs(prev)) < 1e-13


def test_independent_contact_change():
    for row in DATA["contact"]:
        n = row["n"]
        theta = row["phase"]
        v = next(w.modes(n, [theta]))
        odd = np.diff(np.eye(n), axis=0)[0]
        projector = np.outer(odd, odd) / 2

        def energy(t):
            u = (np.eye(n) + np.expm1(-1j * t) * projector) @ sweep(n)
            return np.vdot(v, polynomial(u, w.DEPTH) @ v).real

        step = 1e-5
        slope = (energy(step) - energy(-step)) / (2 * step)
        assert abs(slope - row["slope"]) < 1e-8
        c, s = np.cos(theta), np.sin(theta)
        derivative = 2 * (c + s) - 1 - c / (1 + s)
        assert abs(derivative * row["odd"] - row["slope"]) < 0.0001
        assert np.sign(slope) == np.sign(c)
