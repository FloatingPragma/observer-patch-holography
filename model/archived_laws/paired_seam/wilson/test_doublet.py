"""Check a basis change and a discrete alternative to the broadened spectrum."""

import numpy as np

from .doublet import calculate, records, source, spectrum


def test_screen_only_replay():
    out = calculate()
    assert out["kinetic_modes"] == 72
    assert out["max_line_residual"] < 1e-14
    assert out["dark_over_bright"] < 1e-9
    short, standard, long = out["pooled"]
    assert short["ratio"] < 5 < standard["ratio"] < long["ratio"]
    assert abs(standard["three_bins"] - 13.44921198) < 1e-6
    assert .95 < standard["cum_vs_k_squared"] < .96


def test_pooled_power_survives_a_change_of_frame():
    energy, modes = source()
    times = .02*np.arange(128)
    old = records(energy, modes, times)
    summed = old[0][:2]+old[0][2:]
    source_vector = summed[:, 0]/np.linalg.norm(summed[:, 0])
    frame = np.column_stack((source_vector, [-source_vector[1].conj(), source_vector[0].conj()]))
    rotated = modes.copy()
    rotated[:, :2] = modes[:, :2] @ frame
    new = records(energy, rotated, times)
    combined = new[0][:2]+new[0][2:]
    assert np.linalg.norm(combined[1]) < 1e-10*np.linalg.norm(combined[0])
    for a, b in zip(old, new, strict=True):
        np.testing.assert_allclose(np.kron(np.eye(2), frame.conj().T) @ a, b, atol=1e-13)
        np.testing.assert_allclose(spectrum(a, .02)[1], spectrum(b, .02)[1], atol=1e-11)


def test_launch_and_receiver_frames():
    energy, modes = source()
    theta = np.linspace(.7, 2., len(modes)//2)
    phases = np.exp(1j*np.outer(theta, [1., -1.]).ravel())
    times = .02*np.arange(1024)
    a = records(energy, modes, times)[1]
    b = records(energy, phases[:, None]*modes, times)[1]
    np.testing.assert_allclose(spectrum(a, .02)[1], spectrum(b, .02)[1], atol=1e-11)
    # A coherent sum with unchanged coefficients rotates the preparation.
    before = spectrum(a[:2]+a[2:], .02)[1]
    after = spectrum(b[:2]+b[2:], .02)[1]
    assert np.linalg.norm(before-after) > 1e-4
