import numpy as np
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import returning_wave
from .__main__ import impulse, restricted, smooth_flight


def test_kernel_and_compact_bound_against_independent_fourier_evolution():
    n, tick, width = 64, 8, 5
    coin = np.diag(np.exp(1j * np.array([0.07, -0.07])))
    spectrum = [np.linalg.matrix_power(returning_wave(coin, q, True), tick//2)
                for q in (2*np.pi*np.arange(n)/n)]
    periodic = np.fft.ifft(spectrum, axis=0)
    kernel = impulse(coin, tick)
    np.testing.assert_allclose(kernel, periodic[np.arange(-tick, tick+1) % n], atol=1e-14)
    inp = np.eye(2*n).reshape(n, 2, 2*n)
    propagated = np.fft.ifft(np.array(spectrum) @ np.fft.fft(inp, axis=0), axis=0)
    small = propagated.reshape(2*n, 2*n)[:2*width, :2*width]
    np.testing.assert_allclose(restricted(kernel, width), small, atol=1e-14)
    peak = np.linalg.norm(small, ord=2) ** 2
    assert smooth_flight(kernel, width)[0] <= peak <= (2*tick*np.sin(.07/2))**2


def test_zero_phase_moves_every_supported_packet_clear_of_its_launch():
    kernel = impulse(np.eye(2), 16)
    np.testing.assert_array_equal(restricted(kernel, 8), 0)
    np.testing.assert_allclose(smooth_flight(kernel, 8), [0, .5, .5, 0], atol=1e-14)
