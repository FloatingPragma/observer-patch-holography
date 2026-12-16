"""Compare signed-guide scores, sweep phase and actual free-scalar stress."""

from math import pi, sqrt

import numpy as np

from . import signed_marks as marks

N, WIDTH, R = 960, 1 / 80, 1 / 32
STEP = 8 / N
INDEX = np.arange(721)
DATES = 1 / 8 + INDEX / N


def readings():
    i, g = marks.shape(WIDTH, N)
    c, mean = marks.launch(i, g, INDEX, marks.blank())
    agree = marks.probabilities(c, mean)["agree"]
    square = marks.read(N, c, agree)
    conditional = sqrt(2 / pi) * N * mean / c
    return c, conditional, square


def test_product_sweep_has_no_connected_phase():
    c, _, square = readings()
    for shift in (0, 6 / N, 1 / 16, -1 / 8):
        i, g = marks.shape(WIDTH, N, shift)
        lag = marks.gram(i + 1, i, marks.blank())
        a = pi * (g @ lag @ g)
        z = c * (1 + a)
        assert abs(-N * a.imag - pi / N * square.sum()) < 1e-10
        # One blank and 25 tap preparations per pair. Cross blocks vanish by parity.
        step = np.zeros((len(i) + 1, len(i) + 1), complex)
        step[0, 0], step[1:, 1:] = 1, lag
        vacant = np.eye(1, len(i) + 1)[0]
        launch = sqrt(c) * np.r_[1, -1j * sqrt(pi) * g]
        settings = (vacant, launch)
        trials = np.array([np.kron(x, y) for x in settings for y in settings])
        two = np.diag(trials.conj() @ np.kron(step, step) @ trials.T).reshape(2, 2)
        assert abs(two[1, 1] - z**2) < 1e-13
        phase = np.angle(two)
        assert abs(phase[1, 1] - phase[0, 1] - phase[1, 0] + phase[0, 0]) < 1e-14
        cross = np.array([-1, 1]) @ (-N * two.imag) @ np.array([-1, 1])
        assert abs(cross + 0.15845582336) < 1e-9


def local(x, h, square, reverse=False):
    """Uniform direction cosine bins at a supplied position relative to one centre."""
    r = np.linalg.norm(x)
    assert r >= R - 1e-15
    score = 2 * pi * DATES * square

    def bins(t):
        mu = (0.5 + t - DATES) / r
        if reverse:
            mu = -mu
        lo = np.maximum(-1, mu - 0.5 / (N * r))
        hi = np.minimum(1, mu + 0.5 / (N * r))
        weight = np.maximum(0, hi - lo) / 2
        assert abs(weight.sum() - 1) < 1e-12
        assert abs(weight @ h) < 1e-10
        assert marks.p.radial(t, r, WIDTH) == (0, 0, 0)
        return weight @ score, (weight * (lo + hi) / 2) @ score

    u = bins(0)[0]
    slope = (bins(STEP)[1] - bins(-STEP)[1]) / (2 * STEP)
    return u, slope * x / r


def test_rim_flux_and_field_control():
    c, h, square = readings()
    energy = pi / N * (DATES @ square)
    assert abs(energy - 13.81219330252) < 1e-9
    energy_density, flow, pressure = marks.p.radial(0, WIDTH / 2, WIDTH)
    assert pressure > 0 and flow == 0 and abs(3 * pressure / energy_density - 1) < 1e-13
    nodes, weights = np.polynomial.legendre.leggauss(24)
    for d in (1 / 16, 1 / 8, -1 / 8):
        flux = np.zeros(3)
        for z, weight in zip(nodes, weights, strict=True):
            for side in (-1, 1):
                n = np.array([side * sqrt(1 - z**2), 0, z])
                x = R * n
                y = x - [0, 0, d]
                u, a = local(x, h, square)
                v, b = local(y, h, square)
                rev, opposite = local(y, h, square, reverse=True)
                assert abs(u * R - energy) < 1e-9
                assert abs(v * np.linalg.norm(y) - energy) < 1e-9
                assert abs(rev - v) < 1e-9 and np.linalg.norm(b + opposite) < 1e-8
                stress = np.outer(a, b) + np.outer(b, a) - (a @ b) * np.eye(3)
                flux -= weight * R**2 * (stress @ n) / 4
        expected = np.array([0, 0, np.sign(d) * (energy / d) ** 2])
        assert np.linalg.norm(flux - expected) < 1e-7
    # Per-bin deterministic errors, fixed blank calibration.
    delta = 4 * N**2 * 0.67 * 5e-7 / (STEP * c**2)
    assert energy / R**2 < 14200
    assert R**2 * delta * (28400 + delta) < 5450 < (energy * 8) ** 2
