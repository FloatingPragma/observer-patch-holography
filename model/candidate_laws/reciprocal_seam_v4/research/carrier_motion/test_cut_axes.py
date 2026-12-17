"""Independent checks of the carrier pulse experiment and lifted correlations."""

from math import pi, sqrt

import numpy as np

from ... import charts
from . import cut_axes as a

RAW, D, RESPONSES = a.tape_inputs()
T, LOOPS, CHECKS = a.calibrate(RAW, RESPONSES)
ARMS = list(RAW["slots"])
PAIRS = RAW["pairs"]


def test_same_taps_and_material_operators():
    # No turns / all turns. Reconstruct each spin-one projection from
    # the registered port ray instead of the turn count Fourier table.
    assert max(CHECKS["terminal_residuals"].values()) < 1e-13
    assert CHECKS["single_frame_error"] > 0.27
    p = charts.booked_generators()[list(RAW["slots"].values()), :3, :3]
    proj = np.stack([p.conj(), np.eye(3) - p - p.conj(), p], axis=1)
    w = a.pairing(T, 1)
    for (i, k), m in zip(PAIRS, w, strict=True):
        actual = np.einsum("mij,nji->mn", proj[ARMS.index(i)], proj[ARMS.index(k)]) / 3
        assert np.max(abs(actual - m)) < 1e-13
    # A known convention fixes the relative orientation of three arms.
    directions = 2 * p[:, [2, 0, 1], [1, 2, 0]].imag
    gram = a.dot_products(PAIRS, ARMS, w)
    for word, u in a.orientation(ARMS, gram, LOOPS).items():
        direct = np.linalg.det(directions[list(map(ARMS.index, word))])
        assert abs(direct - u["volume"]) < 1e-12
        assert abs(u["volume"] ** 2 - u["squared_prediction"]) < 1e-12
        assert abs(u["trace"] - u["reverse"]) > 0.037


def test_lift_by_tridiagonal_spin_operator():
    g = a.dot_products(PAIRS, ARMS, a.pairing(T, 1))
    # Diagonalize Jz cos theta + Jx sin theta. This construction does
    # not evaluate a higher character on the observed trace table.
    for j in a.MESH:
        w = a.pairing(T, j)
        m = np.arange(-j, j + 1)
        size = len(m)
        u = (j - m[:-1]) * (j + m[:-1] + 1)
        x = np.diag(np.sqrt(u) / 2, 1)
        for (i, k), p in zip(PAIRS, w, strict=True):
            c = g[ARMS.index(i), ARMS.index(k)]
            r, v = np.linalg.eigh(c * np.diag(m) + sqrt(1 - c * c) * (x + x.T))
            assert max(abs(r - m)) < 1e-12
            assert np.max(abs(p - v * v / size)) < 5e-13
        assert np.max(abs(a.dot_products(PAIRS, ARMS, w) - g)) < 2e-11
        # The angular selection keeps every separate radial reading.
        assert np.max(abs(w.sum(axis=2) - 1 / size)) < 1e-12
        assert np.max(abs(w.sum(axis=1) - 1 / size)) < 1e-12


def test_registered_edge_derivatives():
    signals = a.tapes(D)
    _x, jet = a.derivatives(signals)
    mu = a.labels(1)
    for k, d in D.items():
        f, df, ddf = a.split_jet(jet[k], mu)
        r = sqrt(2) * d / a.N
        assert max(abs(f - 1)) < 1e-9
        assert max(abs(df - 1j * r * mu)) < 1e-8
        assert max(abs(ddf + (r * mu) ** 2)) < 1e-7
    g = a.ranges(PAIRS, ARMS, T, signals)
    assert min(g["eigenvalues"][1:]) > 0.55
    assert abs(g["eigenvalues"][0]) < 1e-8
    lengths, ref = a.reference(RAW)
    assert max(abs(g["cross"][k] - v) for k, v in lengths.items()) < 1.3e-5
    assert max(abs(g["from_home"][k] - v) for k, v in ref["half_echo"].items()) < 1e-6
    assert ref["range_error"] < 0.0251
    q = a.resolution(signals, g, CHECKS["trace_bound"])
    assert q["range_sweeps"] < 0.00027 and q["spin32_absolute_profile"] < 2e-6


def test_profiles_and_continuum_character():
    signals = a.tapes(D)
    wave, straight, _ = a.profiles(PAIRS, T, a.spectrum(signals), 32)
    check, _, _ = a.profiles(PAIRS, T, a.spectrum(signals, 160), 32, 160)
    coarse = a.profiles(PAIRS, T, a.spectrum(signals), 1)[0]
    lengths, _ = a.reference(RAW)
    for k, d in lengths.items():
        assert max(abs(wave[k] - check[k])) < 5e-12
        ref = a.c.pulse(d / a.N, a.N)
        assert np.argmax(wave[k]) == np.argmax(ref)
        assert max(abs(wave[k] - ref)) / ref.max() < 0.00065
        assert max(abs(straight[k] - ref)) / ref.max() > 0.49
    assert max(abs(coarse["FG"] - wave["FG"])) > 0.2
    # Independent contraction of exact linear phases against the
    # finite extracted split weights gives the rotation character.
    j = 32
    w = a.pairing(T, j)
    u, v = 3.9, 5.4
    mu = a.labels(j)
    cs = 3 * mu @ w @ mu
    x, y = np.array([u, v]) / (2 * sqrt(j * (j + 1)))
    theta = np.arccos(np.cos(x) * np.cos(y) + cs * np.sin(x) * np.sin(y))
    predicted = np.sinc((2 * j + 1) * theta / pi) / np.sinc(theta / pi)
    observed = np.exp(-1j * u * mu) @ w @ np.exp(1j * v * mu)
    assert max(abs(observed - predicted)) < 5e-12
