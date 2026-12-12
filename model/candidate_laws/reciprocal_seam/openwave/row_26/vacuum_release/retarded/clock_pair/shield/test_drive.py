"""Recover the signed responses directly from the four crossed amplitudes."""

import json
from itertools import product

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield import (
    drive as d,
    paired,
)


def test_signed_pilot():
    rng = np.random.default_rng(239)
    F = 0.96
    n = np.arange(51)[:, None]
    X = rng.normal(size=(5, 16, 16)) * 1e-4
    D, Y = rng.normal(size=(2, len(n), 5, 3)) * 0.002
    # Extreme phase challenge, including non-symmetric phases.
    T = 334
    for impulse in (True, False):
        raw = d.run(X, F, D, Y, T, impulse)
        s, t = (0, n) if impulse else (T - n, T)
        observed = np.zeros((2, 5))
        for a, b, sigma, tau in product(range(2), range(2), (-1, 1), (-1, 1)):
            m, p = d.orders(a)
            r, q = d.orders(b)

            def phase(i, j):
                return (m + i * p) @ X @ (r + j * q)

            # Conjugate endpoint ordering. The interaction term is already
            # included in the causal pilot Y.
            price = s * (phase(sigma, tau) - phase(-sigma, tau)) + t * (
                phase(-sigma, tau) - phase(-sigma, -tau)
            )
            cross = (phase(1, 1) + phase(-1, -1) - phase(1, -1) - phase(-1, 1)) / 4
            price = price + 2 * (t - s) * sigma * tau * cross
            j = 1 + b - a
            amp = np.exp(
                -1j * price - 16 * sigma * tau * (D[:, :, j] - 1j * Y[:, :, j])
            )
            observed[b] += (
                F * F * (d.window((T - n) * d.C / 64) * amp.imag).sum(axis=0) / 4
            )
        for i, r in enumerate(raw["rows"]):
            np.testing.assert_allclose(
                [r["near"], r["far"]], observed[:, i], atol=1e-13, rtol=0
            )


def test_controls():
    bank = json.loads((d.HERE / "readings.json").read_text())
    m = paired.data()
    for key in ("main", "control"):
        h = m[key]
        assert abs(h["mobility"] - 1 / 32) < 1e-14
        assert abs(h["source_fraction"] - 1 / 4) < 1e-14
        assert min(np.linalg.eigvalsh(h["rho"])) > -1e-14
    for r in m["rows"]:
        assert r["inward"] > 0
        np.testing.assert_allclose(
            r["control_inward"], -r["inward"], rtol=1e-11, atol=0
        )
        # Adding a common artificial term must survive the sign average.
        x, y = r["inward"], r["control_inward"]
        trial = 1e-10
        assert abs((x + trial + y + trial) / 2 - trial) < 1e-20
    for u, v in zip(bank["coarse"]["runs"], bank["fine"]["runs"], strict=True):
        for a, b in zip(u["rows"], v["rows"], strict=True):
            assert abs(a["ratio"] / b["ratio"] - 1) < 0.02
            if u["impulse"]:
                assert abs(b["ratio"] - 1) < 0.002
            assert abs(b["front_ratio"] - 1) < 0.003


def test_earlier_comparisons():
    earlier = json.loads((d.HERE.parent / "readings.json").read_text())
    for run in earlier["fine"]["runs"]:
        for row in run["rows"]:
            r = row["R"]

            def f(x):
                return (x + 1) ** 2 / (x * x + x / 2 + 1 / 4) ** 1.5

            assert (
                abs(row["kick_ratio"] / ((f(r) - f(r + 1)) * r * (r + 1)) - 1) < 0.0006
            )
            assert abs(row["work_ratio"] - 1) < 0.001
            np.testing.assert_allclose(row["gap_AB"], row["gap_BA"], rtol=1e-9, atol=0)
