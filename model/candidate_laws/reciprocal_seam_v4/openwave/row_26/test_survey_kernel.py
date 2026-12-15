"""Cross-check the chart section, raw comparison algebra and held motion."""

import json
from math import pi
from flint import arb, ctx
import numpy as np
from scipy.spatial import ConvexHull
from scipy.linalg import eigvalsh
from . import survey_kernel as s
from . import moving_source as m


def test_measured_support():
    h = s.report()
    saved = json.loads(s.OUT.read_bytes())
    for key in (
        "top",
        "bottom",
        "components",
        "manifest_sha256",
        "level",
        "seed",
        "holders",
        "scale",
    ):
        assert json.loads(json.dumps(h.pop(key))) == saved.pop(key)
    assert saved.keys() == h.keys()
    for k, v in saved.items():
        assert np.max(abs(np.asarray(v) - h[k])) <= 1
    # Independent floating hull. The supporting planes of s.heights are
    # certified for every holder by interval arithmetic, no Qhull digest.
    _, ids, g, _ = m.survey()
    _, (a, b) = m.slab.pilot()
    p = g @ np.array([[a, 0, 0], [0, 0, b], [0, b, 0], [0, a, 0]]) / (2 * m.slab.S)
    hull = ConvexHull(p).equations
    for holder, low, high in zip(ids, *s.heights(), strict=True):
        z = hull[:, 2]
        gaps = -hull[:, 3] - hull[:, :3] @ p[holder]
        actual = min(gaps[z > 0] / z[z > 0]), max(gaps[z < 0] / z[z < 0])
        np.testing.assert_allclose(actual, [float(high), float(low)], rtol=0, atol=1e-8)
    with ctx.workprec(128):
        lo, hi, beta, (r, t) = s.calibration()
        assert (r * lo + t * hi).contains(0)
        assert (r * lo * lo + t * hi * hi + lo * hi).contains(0)
        # Symmetric support within this same hull cannot reach the label limit.
        assert arb.pi() ** 2 * (1 - hi * hi) / 8 > arb(s.rl.HIGH)
        assert arb(".01062") < 1 - 8 * arb(s.rl.HIGH) / arb.pi() ** 2 < -lo * hi
        assert beta < arb(s.rl.LOW)
        # Independent endpoint mixture parameter: (height=0, plus both
        # extremes); the same held predictions cannot all fit.
        assert arb.pi() ** 2 * (1 + lo * hi / 2) / 8 > arb(s.rl.HIGH)


def entropy(p):
    return -(p * np.log(p)).sum()


def test_reference_and_held_signal():
    e = m.e
    beta = float(s.calibration()[2])
    q = np.repeat(e.VALUES, e.RANKS)
    target = np.exp(-beta * q)
    target /= target.sum()
    # Check a true nonzero perturbation from the uniform reserve.
    step = 1 / 300000
    assert s.reference()[0][-1] > 729 * step
    x = m.changes()
    for cut in ("A", "B"):
        u = e.labels(cut)
        ref = s.full_reference(cut)
        for c, rho in enumerate(e.triples(ref)):
            p = u.conj().T @ rho @ u
            base = p.diagonal().real
            np.testing.assert_allclose(base, target, atol=2e-13, rtol=0)
            narrow = p.copy()
            narrow[:18, 18:] = narrow[18:, :18] = 0
            np.testing.assert_allclose(narrow, np.diag(target), atol=2e-13, rtol=0)
            assert 0.04044 < np.linalg.norm(p - narrow) < 0.04046
            assert np.min(eigvalsh(p)) > 0
            # Direct check of the signs at B, not using the thermal formula.
            if cut == "B":
                eye = np.eye(27)
                signs = []
                for i, j in [(0, 1), (1, 2), (0, 2)]:
                    swap = eye.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)
                    signs.append(np.trace(rho @ (eye - swap) / 2).real)
                np.testing.assert_allclose(
                    signs, list(map(float, s.reference()[1])), rtol=0, atol=2e-13
                )
            for t in range(4):
                if cut != "BA"[t % 2]:
                    continue
                delta = x[t, c]
                actual = -np.log(base) @ delta
                expected = beta * 0.5 if t == c + 1 else 0
                assert abs(actual - expected) < 2e-14
                measured = (
                    entropy(base + step * delta) - entropy(base - step * delta)
                ) / (2 * step)
                assert abs(measured - expected) < 2e-8
                if expected:
                    assert entropy(base + step * delta) - entropy(base) > 2e-6


def test_two_regions_and_alternative_detector():
    # Kernel coefficients multiply arbitrary six-tuples of independently
    # observed rates, not just the three stationary combinations.
    low, high, beta, p = s.calibration()
    a, b = np.sqrt([(1 + 1 / np.sqrt(5)) / 2, (1 - 1 / np.sqrt(5)) / 2])
    r = np.array([[0, 0], [a, -b], [2 * a, -2 * b], [3 * a, -b], [2 * a, 0], [a, 0]])
    ds = ((r[None, :, :] - r[2:4, None, :]) ** 2).sum(2)

    def coeff(layers, radius=1.0):
        return sum(
            float(w) * np.maximum(0, radius**2 - ds - float(z) ** 2) / radius
            for z, w in layers
        )

    exact = coeff(zip((low, high), p, strict=True))
    np.testing.assert_allclose(
        exact * pi**2 / 8, np.eye(6)[2:4] * float(beta), atol=5e-14, rtol=0
    )
    # Two different vertical profiles have the same second moment.
    # The symmetric one reaches outside the convex hull. A second radius
    # separates them even without a supplied cutoff in height.
    z = np.sqrt(-float(low) * float(high))
    pair = ((-z, 0.5), (z, 0.5))
    np.testing.assert_allclose(exact, coeff(pair), rtol=0, atol=2e-14)
    radius = 0.25
    contrast = coeff(((low, p[0]), (high, p[1])), radius) - coeff(pair, radius)
    assert 0.025 < contrast[0, 2] < 0.028
