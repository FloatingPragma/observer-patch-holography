"""Detector calibration, propagation, and signed controls on the same signal."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic.pilot import (
    strip as s,
)

DATA = json.loads((s.HERE / "traces.json").read_text())


def test_detector_calibration():
    _, base, dt, tilt, _ = s.pilot()
    # The known waveform shift and rotated wave are incident perturbations,
    # with no assumed relation between arrival and bearing.
    for delay, angle in ((1.8e-8, -8e-11), (-3e-9, 4e-11)):
        shot = -delay * dt[:, None] + tilt[:, None] * angle * s.OFFSETS
        rec = s.read(shot, base, dt, tilt)
        for key in ("phase_delay", "centroid", "delay", "carrier_delay"):
            np.testing.assert_allclose(rec[key], delay, rtol=2e-12, atol=1e-22)
        for key in ("phase_bearing", "bearing"):
            np.testing.assert_allclose(rec[key], angle, rtol=2e-12, atol=1e-22)
        # Unknown overall gain and phase disappear from the packet translation.
        coded = shot + (0.2 + 0.1j) * abs(delay) * base[:, None]
        np.testing.assert_allclose(
            s.read(coded, base, dt, tilt)["delay"], delay, rtol=1e-13, atol=1e-22
        )


def test_one_signed_write_against_spatial_modes():
    t0 = 7
    j = 2
    lag = 1
    x = -2
    waves, _, _, _, _ = s.pilot()
    row = np.zeros((s.LENGTH, len(s.X), 6, 3))
    row[t0, s.WIDTH + x, j, lag] = 1
    received = s.propagate(row, waves)
    k = np.arange(96) * 2 * np.pi / 96
    a, b = np.meshgrid(k, k, indexing="ij")
    lam = 4 * (np.sin(a / 2) ** 2 + np.sin(b / 2) ** 2 + np.sin((a - b) / 2) ** 2)
    omega = 2 * np.arcsin(np.sqrt(lam) / 6)
    omega[0, 0] = 0.5

    def shift(r):
        return np.exp(1j * (r[0] * a + r[1] * b))

    initial = shift(-s.g.U[j]) - shift(-s.g.U[j + 1])
    scale = -s.H * 16 / 216 * waves[t0 - lag, j]
    for idx, dx in enumerate(s.OFFSETS):
        here = shift((dx - x - s.DETECTOR // 2, s.DETECTOR))
        assert not np.any(received[: t0 + 1, idx])
        for n in (1, 3, 5, 12, 28):
            check = scale * np.mean(here * initial * np.sin(omega * n) / np.sin(omega))
            np.testing.assert_allclose(received[t0 + n, idx], check, atol=2e-16)


def test_transmitted_record_and_controls():
    b = np.array(DATA["blank"]) @ [1, 1j]
    assert np.argmax(abs(b)) == s.CENTRE
    assert np.argmax(abs(np.array(DATA["sender"]) @ [1, 1j])) == 6
    assert len(DATA["records"]) == 4
    for row in DATA["records"]:
        key = str(row["start"]) + "_" + str(row["direction"])
        outgoing = np.array(DATA["outgoing_derivatives"][key]) @ [1, 1j]
        _, _, dt, tilt, _ = s.pilot(row["direction"])
        v = s.read(outgoing, b, dt, tilt)
        for k, value in v.items():
            np.testing.assert_allclose(value, row["transparent"][k], atol=1e-22)
        # Explicit forward time sum against the calibration, independent of FFT convention.
        phases = np.exp(2j * np.pi * np.outer(np.arange(1, 7), s.T) / len(s.T))

        def component(q):
            return np.imag((phases @ b).conj() * (phases @ q))

        a = component(-dt)
        u = component(tilt)
        np.testing.assert_allclose(
            a @ component(outgoing[:, 2]) / (a @ a), v["phase_delay"], atol=1e-22
        )
        gradient = sum(dx * outgoing[:, j] for j, dx in enumerate(s.OFFSETS)) / 10
        np.testing.assert_allclose(
            u @ component(gradient) / (u @ u), v["phase_bearing"], atol=1e-22
        )
        assert 1.34e-8 < v["phase_delay"] < 1.36e-8
        assert -1.21e-10 < v["phase_bearing"] < -1.17e-10
        assert 0.9 < v["residual"] < 0.94
        assert v["phase_delay_residual"] < 0.05 and v["phase_bearing_residual"] < 0.07
        for mode in ("transparent", "other_band", "negative"):
            r = row[mode]
            assert min(r["delay"], r["centroid"], r["phase_delay"]) > 0
            assert max(r["phase_bearing"], r["bearing"]) < 0
        assert row["positive"]["phase_delay"] < 0 < row["positive"]["phase_bearing"]
        assert row["opposite_source"]["phase_delay"] > 0
        assert row["opposite_source"]["phase_bearing"] > 0
        assert row["blocked"]["phase_delay"] == row["blocked"]["phase_bearing"] == 0
        assert row["flat"]["phase_delay"] > 0
        assert abs(row["flat"]["phase_bearing"]) < 5e-18
