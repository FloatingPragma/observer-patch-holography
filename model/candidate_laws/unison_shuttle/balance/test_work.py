"""Separate readings of the gains, work and shared errors on every settlement."""

import json

import numpy as np

from ...unison_loom import balance
from ..relay.test_paths import Arm
from . import work
from .work import prices


def test_deliveries():
    data = json.loads((work.HERE / "work.json").read_text())
    assert data["manifest"] == work.records.booking.digest(work.ROOT / "manifest.json")
    for name, info, tape in work.records.cases(work.ROOT):
        arm = Arm(info, tape)
        loss, flux, mesh = work.currents(info, tape)
        np.testing.assert_array_equal(flux, arm.gain)
        np.testing.assert_array_equal(
            loss, (abs(arm.old_high - arm.old_low) == 2).sum(1)
        )
        D = balance.design(info)[0]
        C = balance.loops(info, D)
        B = 2 * C / abs(C).sum(0)
        tape["close"][:-1] = np.nan
        y, z = prices.instruments(tape)
        for key, T in [("full", len(loss)), ("early", 24)]:
            row = data["cases"][name][key]
            f = flux[:T]
            mask = loss[:T] == 0
            prior = np.tri(T, k=-1)
            incoming = prior @ (f - z[:T] @ B.T)
            for price, _, observations in work.instrument(mesh, f, y[:T], z[:T]):
                first = price == "first"
                H = 2 * np.eye(T, k=-1) if first else np.eye(T, k=-1) + np.eye(T)
                L = H @ np.tri(T) / 12
                expected = np.sum((2 * incoming + f) * f, axis=1) / 12
                if not first:
                    expected -= np.sum((f @ B) * z[:T], axis=1) / 12
                loop, R = observations["loop"]
                np.testing.assert_allclose(loop, expected, atol=1e-9)
                np.testing.assert_allclose(
                    R, (39 / 25) * (L @ L.T) * ((f @ B) @ (f @ B).T), atol=1e-9
                )
                for meter, (x, S) in observations.items():
                    sel = x[mask]
                    V = S[np.ix_(mask, mask)]
                    stat = row[price][meter]
                    np.testing.assert_allclose(
                        [stat["value"], stat["se"] ** 2, stat["chi2"]],
                        [sel.sum(), V.sum(), sel @ np.linalg.solve(V, sel)],
                        atol=1e-8,
                    )
                # Independent tridiagonal weighting from the closed trip reader.
                joint, J = observations["joint"]
                for a in (mask.astype(float), (-1.0) ** np.arange(T)):
                    weighted = a[:, None] * f
                    weights = H.T @ weighted / 12
                    cost = (weighted * f).sum() / 12 if first else 0
                    r = prices.combine(
                        prices.kick_matrix(mesh), y[:T], z[:T], f, weights, cost
                    )
                    np.testing.assert_allclose(
                        [r["value"], r["se"] ** 2], [a @ joint, a @ J @ a], atol=1e-8
                    )
                # Suppress the charged work terms to test the reader's zero point.
                zero = prices.combine(
                    prices.kick_matrix(mesh),
                    y[:T],
                    z[:T],
                    f,
                    np.zeros_like(f, dtype=float),
                    0,
                )
                assert zero == dict(value=0, se=0)
