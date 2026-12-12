"""Build the two record distributions directly on a finite exterior."""

import json
import numpy as np
from scipy.special import ndtr
from . import read as r


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def test_record_pairs():
    patch, edges = r.joint.setup()
    _, V = r.held.r.patch()
    idle = np.array([[V(c)[e] for e in edges] for c in r.held.r.MATCHED], float)
    taps = list(r.joint.OUT)
    faces = np.arange(len(patch["ids"]))
    C = np.equal.outer(patch["left"], faces).astype(float) - np.equal.outer(
        patch["right"], faces
    )
    area = np.array(patch["corners"]) / 6
    lam, U = np.linalg.eigh((C / area) @ C.T)
    f = 9 * np.sqrt(np.where(lam > 1e-10, lam, 0) / (1 - lam / 36))
    noise = (U[taps] * f) @ U[taps].T
    launch = np.zeros(len(C))
    launch[6] = 3
    modes = np.column_stack(
        [0 * launch, launch, -3 * C[:, 0], 3 * C[:, 1], -3 * C[:, 3]]
    )
    service = np.array([0.5, 0.5, 0, 0, 0])
    tickets = np.array([344, 0, 5, 29, 30]) / 408
    h = 1 / 20
    eps = 1 / 1024
    p = np.array([-1, 0, 1])
    q = np.array([1, -2, 1])
    w = np.array([1.0, 3.0, 2.0])

    for n in [0, 1, 2, 5, 16, 63, 211]:
        theta = 2 * np.arcsin(np.sqrt(lam.clip(0) / 36))
        E = (U[taps] * (np.cos((n + 0.5) * theta) / np.cos(theta / 2))) @ (U.T @ modes)
        centres = (idle[:, None, :] + E.T).reshape(15, 6)

        def covariance(x, alt=False):
            weights = eps * (
                (1 / 6 + x[:, None]) * service + (1 / 6 - x[:, None]) * tickets
            )
            assert np.min(weights) >= 0 and abs(weights.sum() - eps) < 1e-16
            weights = weights.ravel()
            mu = weights @ centres
            H = noise + (centres.T * weights) @ centres - np.outer(mu, mu)
            T = np.array(r.ALT if alt else r.X, float)
            return T @ H @ T.T

        def contrast(x, alt=False):
            return np.linalg.det(covariance(h * x, alt)) - np.linalg.det(
                covariance(-h * x, alt)
            )

        assert contrast(q) > 0.0004 and contrast(p, True) < 0
        assert abs(contrast(q, True)) < 1e-11
        ratio = contrast(p) / contrast(q)
        assert 0.25 < ratio < 16 / 33
        y = p - ratio * q
        assert abs(contrast(y)) < 1e-11
        assert contrast(y, True) < 0
        if n in (1, 63):
            # Integrate the analogue sum bins, before the negligible remote
            # wraps and six-word rounding losses bounded in the joint replay.
            edges_y = np.arange(-21888, 21889) / 171
            shifts = np.r_[0.0, centres.sum(axis=1)]
            z = (edges_y[None, :] - shifts[:, None]) / np.sqrt(noise.sum())
            bins = np.where(z[:, 1:] < 0, np.diff(ndtr(z)), -np.diff(ndtr(-z)))
            weights = np.r_[1 - eps, np.tile(eps * (service + tickets) / 6, 3)]
            tangent = np.r_[0.0, np.kron(y, service - tickets)]
            rate = (tangent @ bins) @ np.log(weights @ bins)
            measured = w @ covariance(0 * p) @ w
            assert abs(rate * measured / float(r.K) + 1) < 0.001
        # Use residual pairs on separately constructed copies. Vary the
        # complementary pair and its units while retaining the same Z.
        for A in (np.eye(3)[:2], np.array([[1, -1, 0], [0, 7, -7]])):

            def pair(x):
                M = covariance(x)
                s = w @ M @ w
                F = A - np.outer(A @ M @ w / s, w)
                return np.linalg.det(F @ M @ F.T)

            for t in [0.01, 0.05, 0.1]:
                plus, minus = pair(t * y), pair(-t * y)
                assert 0 < plus < minus
                recovered = (
                    (minus - plus)
                    / (minus + plus)
                    * (w @ covariance(0 * p) @ w)
                    / (2 * t * eps)
                    * 17
                    / 1032
                )
                assert abs(recovered - float(r.W)) < 2e-10
