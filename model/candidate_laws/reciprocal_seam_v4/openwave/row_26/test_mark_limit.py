"""Predict all three pulse moments from ordered returns shifted by one sweep."""

import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import schur

from . import signed_marks as marks
from .test_mark_replay import sweep


def predicted(n, width, shift=0):
    i, g = marks.shape(width, n, shift)
    m = marks.ORIGIN + i / n
    # <J(i) Ω, F J(j) Ω> = W_(i-j+1), with the negative lags conjugated.
    lag = i[:, None] - i[None, :] + 1
    w = marks.blank()[abs(lag)]
    signed = np.where(lag < 0, w.conj(), w)

    def price(profile):
        return -pi * n * (profile @ signed @ profile).imag

    total = price(g)
    clock = (price(g + m * g) - price(g - m * g)) / 4
    return np.array([total, clock, price(m * g) + total / n**2])


def measured(n, indices, empty, agreement):
    m = marks.ORIGIN + indices / n
    squared = marks.read(n, empty, np.asarray(agreement))
    return pi / n * np.array([m**j @ squared for j in range(3)])


def test_sweep_shift_vs_probability_records():
    for row in json.loads(marks.OUT.read_text())["pulses"]:
        n, width = row["sweeps_per_unit"], row["width"]
        forecast = predicted(n, width)
        stops, data = marks.trials(width, n)
        fresh = measured(n, stops, data["blank_chance"], data["agree"])
        np.testing.assert_allclose(fresh, forecast, rtol=0, atol=2e-9)
        assert (stops[0], stops[-1]) == (row["first_stop"], row["last_stop"])
        stored = measured(n, stops, row["empty"], row["agreement"])
        # The stored agreement is rounded to 15 places before amplification by N².
        np.testing.assert_allclose(stored, forecast, rtol=0, atol=1e-6)

    for shift in (-1 / 32, 1 / 32):
        width, n = marks.p.WIDTHS[0], marks.BASE
        stops, data = marks.trials(width, n, shift)
        values = measured(n, stops, data["blank_chance"], data["agree"])
        np.testing.assert_allclose(
            values, predicted(n, width, shift), rtol=0, atol=2e-9
        )
        assert abs(values[1] / values[0] - (marks.p.M0 + shift)) < 1e-10


def test_direct_guide_phase_current_and_frequency():
    # Row and column are the two distinct guides, with the blank in slot zero.
    u = sweep(28)
    seed = np.zeros_like(u)
    seed[13:15, 13:17] = np.array([1, 1, -1, -1]) / sqrt(8)
    n, xi = 16, 0.25
    g = np.array([0, 0.2, -0.4, 0.15, 0])
    packet = np.zeros_like(seed)
    for weight in g[::-1]:
        packet = u.conj().T @ packet @ u.conj() + sqrt(pi) * weight * seed

    def step(x):
        return u @ x @ u.T

    def current(x):
        return -n * np.vdot(x, step(x)).imag

    slopes = n / 2 * (np.r_[g[1:], 0] - np.r_[0, g[:-1]])
    total = pi / n * (slopes @ slopes)
    assert abs(current(packet) - total) < 2e-12
    c = 1 / (1 + xi * np.vdot(packet, packet).real)
    x = -1j * sqrt(xi) * packet
    x[0, 0] = 1
    x *= sqrt(c)
    for h in slopes:
        tap = 2 * (x[0, 0].conjugate() * np.vdot(seed, x)).real / sqrt(8)
        assert abs(tap - sqrt(pi * xi / 2) * c * h / n) < 2e-13
        assert abs(current(x) - xi * c * total) < 2e-12
        x = step(x)

    following = step(packet)
    past = u.conj().T @ packet @ u.conj()

    def action(a, b):
        return n / 2 * (np.linalg.norm(b - a) ** 2 - np.linalg.norm(step(a) - a) ** 2)

    eps = 0.25
    for direction in (seed, 1j * seed):
        plus, minus = packet + eps * direction, packet - eps * direction
        varied = action(past, plus) + action(plus, following)
        assert abs(varied - action(past, minus) - action(minus, following)) < 2e-12
    phase = np.exp(-1j * eps)
    twist = action(packet, phase * following) - action(
        packet, phase.conjugate() * following
    )
    assert abs(twist / (2 * np.sin(eps)) - total) < 2e-12
    # Conjugating the launch kernels and both turns reverses the price.
    assert abs(-n * np.vdot(packet.conj(), following.conj()).imag + total) < 2e-12

    tri, v = schur(u, output="complex")
    z = np.diag(tri)
    theta = -np.angle(z[:, None] * z[None, :])
    theta[abs(abs(theta) - pi) < 1e-12] = pi
    weights = abs(v.conj().T @ packet @ v.conj()) ** 2
    assert abs(n * np.sum(weights * np.sin(theta)) - total) < 2e-10
    signed = n * np.sum(weights * theta)
    unsigned = n * np.sum(weights * abs(theta))
    assert unsigned > signed + 0.1
    assert abs(signed - total) < pi**2 * n / 8 * np.linalg.norm(following - packet) ** 2
