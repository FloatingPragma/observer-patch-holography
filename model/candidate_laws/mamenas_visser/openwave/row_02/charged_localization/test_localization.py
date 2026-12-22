import numpy as np

from . import __main__ as experiment


def test_two_tick_position_flight_matches_finite_momentum_blocks():
    coin = np.diag(np.exp(1j * np.array([-0.19, 0.19])))
    rail = np.array([1, 1j]) / np.sqrt(2)
    sites, ticks = 128, 20
    modes = [
        np.linalg.matrix_power(
            experiment.guide.returning_wave(coin, q, True), ticks // 2
        )
        @ rail
        for q in 2 * np.pi * np.arange(sites) / sites
    ]
    expected = np.sum(abs(np.fft.ifft(modes, axis=0)) ** 2, axis=1)
    x, p = experiment.compact_flight(coin, rail, stops=(ticks,))[ticks]
    observed = np.zeros(sites)
    observed[x % sites] = p
    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-13)


def test_shell_count_matches_brute_force_and_parity_window(monkeypatch):
    sites = 256
    monkeypatch.setattr(experiment, "SITES", sites)
    gap = 0.08
    for delta in (0, 0.01, 0.25):
        q = 2 * np.pi * np.arange(sites) / sites
        eps = np.arccos(np.cos(2 * gap) * np.cos(2 * q)) / 2
        count = np.count_nonzero(eps <= gap * (1 + delta) + 1e-13)
        assert experiment.shell(gap, delta)["winding_count"] == count
    alpha = np.sqrt(0.23) * np.exp(0.2j)
    phases = alpha + (-1) ** np.arange(sites) * np.sqrt(0.77) * np.exp(1.3j)
    p = abs(phases) ** 2 / sites
    assert np.max(p) <= 2 / sites
    for shift in (0, 1, 95):
        np.testing.assert_allclose(np.roll(p, shift)[:64].sum(), 64 / sites)


def test_uniform_position_marginals_can_have_opposite_rest_shell_readings():
    sites = 32
    x = np.arange(sites)
    rest = np.ones(sites, complex) / np.sqrt(sites)
    staggered = (-1.0) ** x / np.sqrt(sites)
    projector = np.outer(rest, rest.conj()) + np.outer(staggered, staggered)
    hidden = np.eye(sites) / sites
    coherent = np.outer(rest, rest.conj())
    np.testing.assert_allclose(np.diag(hidden), np.diag(coherent))
    np.testing.assert_allclose(np.trace(projector @ hidden), 2 / sites)
    np.testing.assert_allclose(np.trace(projector @ coherent), 1)
