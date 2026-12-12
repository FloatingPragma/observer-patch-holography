"""Direct mode overlap, free evolution and signed pilot tests."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.history import (
    history as h,
)


def test_quantum_order_ratio():
    # Independent displacement overlaps on the active electric edge. Common
    # longitudinal phases divide out. Compare one nontrivial position.
    k = 2 * np.pi * np.arange(h.P) / h.P
    x, y = k[:, None], k[None, :]
    lam = 6 - 2 * (np.cos(x) + np.cos(y) + np.cos(x - y))
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    amp = np.sqrt(np.sqrt(lam / (1 - lam / 36)) / 36) / h.P
    beta = amp * h.Q * (1 - np.exp(-1j * x)) / np.where(lam, lam, 1)
    for name, t in (("one", 6), ("smooth", 2)):
        z, b, _ = h.sources(name)
        hist = np.zeros_like(z)
        a = amp * np.fft.fft2(np.fft.ifftshift(np.pad(z, (h.P - len(z)) // 2)))
        rot = np.exp(-1j * theta * t)
        for _ in range(t):
            hist += z
            z, b = h.advance(z, b)
        phase = h.Q * h.H / h.K * (hist[16, 16] - hist[17, 16])

        def overlap(inc):
            v = inc * rot
            u = (inc + beta) * rot
            p = np.sum(np.imag(beta * inc.conj() - beta * u.conj()))
            u = u - beta
            return np.exp(
                -np.sum(abs(u - v) ** 2) / 2 + 1j * (p + np.imag(np.sum(u * v.conj())))
            )

        blank = overlap(0 * a)
        np.testing.assert_allclose(abs(blank), h.fringe(t), atol=2e-14)
        np.testing.assert_allclose(overlap(a) / blank, np.exp(-1j * phase), atol=2e-14)
        mixed = (overlap(a) + overlap(-a)) / (2 * blank)
        np.testing.assert_allclose(mixed, np.cos(phase), atol=2e-14)


def test_spectral_work_prediction():
    data = h.run()
    h.f.verify(data, json.loads((h.HERE / "readings.json").read_text()))
    for name in ("one", "smooth"):
        z, _, g = h.sources(name)
        W = h.H * np.sum(g(z) ** 2) / (2 * h.K)
        np.testing.assert_allclose(data[name]["work"], W, atol=1e-14)
        k = np.pi * np.arange(len(z)) / len(z)
        x, y = k[:, None], k[None, :]
        lam = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)
        theta = 2 * np.arcsin(np.sqrt(lam) / 6)
        weight = lam * abs(np.fft.fft2(z)) ** 2
        for row in data[name]["ages"][1:]:
            t = row["age"]
            scale = np.sin(t * theta) / (t * np.where(lam, np.sin(theta), 1))
            est = np.sum(weight * scale**2) / weight.sum()
            np.testing.assert_allclose(est, row["ratios"]["rms"], atol=2e-14)
            assert 0 < row["ratios"]["clock"] < est + 1e-12
            assert row["light"]["slope"][1] > 0 > row["late"]["slope"][1]
            assert row["light"]["bearing"][1] < 0 < row["late"]["bearing"][1]
            assert (
                row["light"]["bearing_slope"][1] < 0 < row["late"]["bearing_slope"][1]
            )


def test_actual_signs_and_clock_controls():
    z, b, _ = h.sources("smooth")
    for _ in range(2):
        z, b = h.advance(z, b)
    h.f.verify(h.pilot(b), h.pilot(-b))
    assert not np.any(h.pilot(b * 0)["delay"])
    slot = 68
    j = h.f.lens.signal(h.f.END)[slot, 0]
    v = h.vacuum()[0]

    def gate(w):
        return v**4 * np.sin(2 * w / h.K)

    source = b[16 + h.X, 16]
    current = (gate(source + j) - gate(source - j)) / 2 - gate(j)
    # Independent free advances for the net expected optical current.
    z = np.zeros((256, 256))
    z[h.X, 0] = current / len(h.X)
    B = np.zeros_like(z)
    traces = np.zeros((h.f.END + 1, 2, 7))
    for t in range(slot + 1, h.f.END + 1):
        z, B = h.advance(z, B)
        traces[t] = B[tuple(np.moveaxis(h.STATIONS, -1, 0))]
    base, response = h.reference(slot, 96)
    comparison = response @ (-2 * np.sin(source / h.K) ** 2)
    np.testing.assert_allclose(traces.reshape(-1, 14), comparison, atol=5e-16)
    diff = h.f.lens.smooth(traces, 96)
    np.testing.assert_allclose(
        h.c.bearing(base, diff), h.pilot(b)["bearing"], atol=1e-15
    )


def test_smooth_limit_on_larger_free_chart():
    s = 40
    n = 8 * s
    x = np.arange(-n // 2, n // 2)[:, None]
    y = x.T
    z = np.maximum(0, 1 - (x * x + x * y + y * y) / s**2) ** 3.5
    k = np.arange(n) * np.pi / n
    lam = 4 * (np.sin(k[:, None]) ** 2 + np.sin(k) ** 2 + np.sin(k[:, None] - k) ** 2)
    weight = lam * abs(np.fft.fft2(z)) ** 2
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    for tau in (0.2, 0.4, 1.0, 2.0):
        t = int(tau * s)
        response = np.sin(t * theta) / (t * np.where(lam, np.sin(theta), 1))
        np.testing.assert_allclose(
            np.sum(weight * response**2) / weight.sum(),
            h.scaled_clock(tau) / h.scaled_clock(0),
            rtol=0,
            atol=0.00063,
        )
