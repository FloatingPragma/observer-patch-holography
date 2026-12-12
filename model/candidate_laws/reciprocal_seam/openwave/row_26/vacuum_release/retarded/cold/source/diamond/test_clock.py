"""Check the charge-tagged phase, directional powers and thermal comparisons."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond import (
    clock as c,
)


def fields(n):
    x = np.exp(2j * np.pi * np.arange(n) / n)
    a, b = x[:, None], x[None, :]
    lam = abs(1 - a) ** 2 + abs(1 - b) ** 2 + abs(a - b) ** 2
    lam[0, 0] = 1
    om = np.sqrt(lam * (1 - lam / 36))
    flux = np.sqrt(lam / (36 * om)) / n
    flux[0, 0] = 0
    kick = 4 * (1 - a) / (6 * n * np.sqrt(lam * om))
    return 2 * np.arcsin(np.sqrt(lam) / 6), flux * (1 + a) / 2, flux, kick


def test_transverse_insertion():
    # A one-insertion coherent arm between the two signed flux measurements.
    theta, pair, single, kick = fields(36)
    for t in (1, 11):
        for s in range(t):
            for detector in (pair, single):
                early = detector
                late = detector * np.exp(1j * theta * t)
                arm = kick * np.exp(1j * theta * s)
                v = np.exp(-np.vdot(arm, arm).real / 2)
                z = np.vdot(late, early)
                dressed = v * (z - np.vdot(late, arm) * np.vdot(arm, early))
                if detector is pair:
                    np.testing.assert_allclose(dressed, v * z, atol=1e-16, rtol=0)
                elif (t, s) == (1, 0):
                    assert abs(dressed - v * z) > 1e-5


def test_raw_two_time_rates():
    theta, pair, _, _ = fields(48)
    slots, f, clocks = c.pulses(7, 40, 2)
    # Direct ordered covariance of the two-face instrument.
    arms = pair.ravel()[None] * np.exp(1j * np.outer(slots, theta))
    cov = arms.conj() @ arms.T
    rec = c.read(c.spectrum(48, 2**16), 7, 40, 2)
    np.testing.assert_allclose(rec["power"], (f @ cov @ f).real, rtol=1e-9)
    gaps = np.array(
        json.loads((c.HERE / "readings.json").read_bytes())["source"]["gaps"]
    )
    ratio = gaps[1] / gaps[0]
    delta = np.array([-ratio, ratio - 1, 1])
    work = delta @ np.r_[0, np.cumsum(gaps)]
    for name, hand in zip(["ordinary", "activation", "interval"], clocks, strict=True):

        def line(x):
            b = f * np.exp(1j * x * hand)
            return (b @ cov @ b.conj()).real

        def entropy_derivative(x):
            weights = np.cumprod([1.0, *(line(-x * g) / line(x * g) for g in gaps)])
            p = weights / weights.sum()
            return -np.log(p) @ delta

        h = 1e-5
        value = (entropy_derivative(h) - entropy_derivative(-h)) / (2 * h)
        np.testing.assert_allclose(value, work * rec[name], atol=4e-8)


def test_central_clock():
    for R in (42, 48, 55):
        for r in (0, 0.5, 1.5):
            left, right = (R - r) / c.mesh.C, (R + r) / c.mesh.C

            def flow(s):
                return left * right * np.expm1(s) / (right + left * np.exp(s))

            h = 1e-4
            slope = 2 * np.pi * (flow(h) - flow(-h)) / (2 * h)
            np.testing.assert_allclose(
                slope, np.pi * (R - r * r / R) / c.mesh.C, rtol=1e-9
            )
            for T in [334, 392]:
                assert 2 * R / c.mesh.C < T
                assert T - right > 64 / c.mesh.C + 1


def test_slopes():
    results = json.loads((c.HERE / "readings.json").read_bytes())
    assert abs(c.continuum(64) - np.pi) < 0.0008
    for k, row in results["2048"].items():
        for col in ("ordinary", "activation", "interval"):
            assert abs(row[col] - results["1024"][k][col]) < 0.0009
        assert row["activation"] < 8 / np.pi
        assert row["interval"] > row["activation"]
