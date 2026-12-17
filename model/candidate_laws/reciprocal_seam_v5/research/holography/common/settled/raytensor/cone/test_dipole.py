"""Recheck the source table separately from the conditional clock conversion."""

import json

import numpy as np

from . import dipole as d


def test_replay():
    data = d.run()
    d.experiment.replay(data, json.loads((d.ROOT / "dipole.json").read_text()))
    for name, x in data["cases"].items():
        assert np.all(np.array(x["marks"]).sum(axis=(-2, -1)) == d.N)
        assert np.max(abs(d.N / (d.N + np.array(x["rejected"])) - 7 / 32)) < 3e-6
        target = {"sharp": 1, "reverse": -1}.get(name, 0) * np.array(
            [0.6, 0.8, 0, 49 / 80]
        )
        for reader in ["coupled", "sign_only"]:
            p, w = np.array(x[reader]).T
            assert np.all(abs(p - target) < w)
        lo, hi = x["projected_unknown_slope"]
        assert lo < target[-1] < hi
        z, e = x["projected"]
        for reader in ["coupled", "sign_only"]:
            held, band = x[reader][-1]
            assert abs(z - held) < e + band
        if name in ("sharp", "independent"):
            b, t = data["unsigned"]["ray" if name == "sharp" else "mixture"]
            assert abs(z - b) < e + t
        assert abs(x["opposite"][0] - x["expansion"][0] * d.R / (2 * d.S)) < 1e-14


def test_single_sign_distinguishes_old_bit_tie():
    v, w, _ = d.panel.design()
    a = v @ np.array([0.6, 0.8, 0]) / 3
    mu = w @ (a * a)
    np.testing.assert_allclose(mu, 1 / 54)
    for q in d.gates(v, w):
        h = q @ (a * a)
        for sense in d.SIGNS:
            old = d.joint(q @ a, h, mu, sense, True)
            np.testing.assert_allclose(old, d.joint(0, h, mu, sense, True), atol=1e-14)
            delta = d.joint(q @ a, h, mu, sense) - d.joint(0, h, mu, sense)
            np.testing.assert_allclose(delta.sum(axis=0), 0, atol=1e-14)
            np.testing.assert_allclose(abs(delta).sum(), abs(q @ a), atol=1e-14)


def test_proper_correction():
    u = np.array([0.6, 0.8, 0])
    zeros = u * 0
    sharp = np.outer(u, u)
    for m, D in [(u, sharp), (zeros, sharp), (zeros, sharp * 0), (u / 2, sharp / 2)]:
        for r in (0.25, d.R):
            e = d.V / d.R
            h = d.clock(r, e, m, D)
            assert abs(h - d.clock(r, -e, m, D) - d.K * r * r * (m @ e)) < 1e-14
            expected = (
                d.K / 4 * (1 + r * r + 2 * r * r * (m @ e) - (1 - r * r) * (e @ D @ e))
            )
            assert abs(h - expected) < 1e-14
    assert (
        abs(
            d.clock(0.25, e, zeros, sharp * 0, False)
            - d.clock(0.25, e, zeros, sharp * 0)
        )
        > 0.03
    )


def test_areal_endpoints():
    """Solve for a fixed pencil area and difference successive cone arrivals."""
    from scipy.optimize import brentq

    r = d.R
    m = np.array([0.3, 0.4, 0])
    D = 2 * np.outer(m, m)
    e = d.V / r

    def conformal(u, z):
        Y = np.r_[np.sinh(u) + z * np.cosh(u), z * e]
        q = Y[0] ** 2 + 2 * Y[0] * (m @ Y[1:]) + Y[1:] @ D @ Y[1:]
        return -d.K / 4 * (np.cosh(u) + z * np.sinh(u)) * (q - (np.trace(D) - 1) / 7)

    def rate(eps):
        def endpoint(u):
            return brentq(
                lambda z: z * np.exp(eps * conformal(u, z)) - r, 0, 1, xtol=1e-15
            )

        t = 1e-4
        z = endpoint(0)
        drift = (endpoint(t) - endpoint(-t)) / (2 * t)
        return np.exp(2 * eps * (conformal(0, z) - conformal(0, 0))) * (
            1 - z * z + 2 * drift
        )

    step = 0.001
    measured = (rate(step) - rate(-step)) / (4 * step * r * r)
    assert abs(measured - d.clock(r, e, m, D)) < 1e-8
