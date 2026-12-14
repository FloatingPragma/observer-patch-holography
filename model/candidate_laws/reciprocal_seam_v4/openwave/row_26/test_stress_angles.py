"""Receiver, orientation, latency and null checks for the angular calibration."""

import json
from math import pi

import numpy as np

from . import stress_angles as m
from .history_check import compare


def half_trace(mats):
    return np.trace(mats, axis1=1, axis2=2).mean(axis=0) / 2


def test_effects_and_controls():
    secant = m.short(pi / 4)
    reset, phase = 2 * m.short(pi / 6) - secant
    eye = np.eye(9)
    assert abs(half_trace(reset) - eye / 2).max() < 1e-13
    assert abs(half_trace(phase) - 3 / 8 * (m.w.P - eye / 3)).max() < 1e-13
    assert abs(half_trace(phase) - half_trace(secant[1, ::2])).max() < 1e-13
    assert abs(half_trace(m.w.effects()) - (eye + 3 * m.w.P) / 8).max() < 1e-13
    # At reference a phase alone cannot define an area.
    assert abs(m.w.transfer(eye / 9, phase)).max() < 1e-13
    mixed = (reset + 2 * phase) / 3
    assert abs(m.w.transfer(eye / 9, mixed) - np.eye(2) / 6).max() < 1e-13
    # A single orientation on the short path fails even on |01>.
    assert 0.077 < 12 * abs(half_trace(mixed[::2]) - half_trace(mixed))[1, 1] < 0.078
    # The anisotropy perturbation has zero slope but positive finite area excess.
    d = m.w.transfer(m.w.unseen(), mixed)
    assert abs(half_trace(d)) < 1e-13
    for j in (-1, 1):
        det = np.linalg.det(np.eye(2) / 6 + j * d / 2000)
        assert det.min() > 0.027
        assert 1.97e-7 < (1 / (36 * det) - 1).mean() < 1.98e-7


def test_actual_short_receiver():
    # Complex ordered pair with both marginals nontrivial. Forget the sender
    # choice before forming the four raw probabilities for each matrix entry.
    x, axes = list(m.frames())[7]
    a, b = axes
    v = np.array([1, 1j, 0, 0, 2, 0, 0, 0, 1 - 2j])
    rho = m.w.project(v) / np.vdot(v, v)
    left = np.trace(rho.reshape(3, 3, 3, 3), axis1=1, axis2=3)
    g = (np.eye(9) + 1j * np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]) / (1 + 1j)

    def secant(theta):
        rows = []
        for sign in (1, -1):
            tag = m.w.project(np.cos(theta) * x + sign * np.sin(theta) * a)
            other = m.w.project(np.cos(theta) * x - sign * np.sin(theta) * a)
            phase = np.kron(m.w.E, m.w.E + np.expm1(-1j * pi / 6) * other)
            start = (np.kron(left, tag) + 2 * phase @ rho @ phase.conj().T) / 3
            out = g @ start @ g.conj().T
            raw = [
                np.vdot(np.kron(h, m.w.E), out).real
                for h in (
                    m.w.project(x + b) / 2,
                    m.w.project(x - b) / 2,
                    m.w.project(a),
                )
            ]
            assert min(raw) >= 0 and abs(sum(raw) - 1) < 1e-13
            rows.append(raw[0] - raw[1])
        return (rows[0] - rows[1]) / (2 * np.sin(2 * theta))

    # Two new points instead of the calibration angles.
    u = 2 * secant(pi / 6) - secant(pi / 4)
    assert abs(u - m.w.transfer(rho, m.operators()[0])[7, 1, 0]) < 1e-13
    assert (
        abs(
            u
            - (secant(pi / 8) + secant(3 * pi / 8)) / 2
            - (secant(pi / 8) - secant(3 * pi / 8)) / np.sqrt(2)
        )
        < 1e-13
    )


def test_release():
    archive = json.loads(m.OUT.read_bytes())
    compare(m.read(), archive, ("slots", "angular", "entropy"))
    assert archive["spatial_area"] is None
    cases = archive["cases"]
    a, b = (cases[n]["angular"] for n in ("plus", "minus"))
    change = np.subtract(a, b)
    assert abs(change[2, -1] - 16 * change[1, -1]) <= 17 and change[1, -1] > 0
    # Coherent launch on all 243 words. Check against the separate terminal signs.
    rng = np.random.default_rng(2726)
    v = rng.normal(size=243) + 1j * rng.normal(size=243)
    rho = m.w.project(v) / np.vdot(v, v)
    _, _, layers, _ = m.t.j.prepare()
    rates = m.t.reg.channels(rho)[:, -3:].sum(axis=1)
    assert abs(m.slopes(rho, layers, m.operators()) + 3 * (rates - 1 / 3)).max() < 1e-13
