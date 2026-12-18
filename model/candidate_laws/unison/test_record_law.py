"""Check the innovation recursion against complete, unfiltered Gaussian paths."""

import numpy as np
import pytest

from . import record_law


def dense_law(k, s, drive, kick, drift):
    """One fixed transfer path. Each column is a separate standard normal.

    The final column is the affine offset. Append the three readouts in order
    while propagating every noise source through all later measurements.
    """
    basis = np.eye(2 + 6 * len(drive) + 1)
    x, p = np.sqrt(1.5) * basis[:2]
    blocks = basis[2:-1].reshape(len(drive), 6, -1)
    rows = []
    for impulse, (ey, fy, ep, fp, ez, fz) in zip(drive, blocks, strict=True):
        rows.append(np.sqrt(k) * x + ey / np.sqrt(s))
        p = p + kick * x + impulse * basis[-1] + np.sqrt(s * k / 4) * fy
        rows.append(p + ep / np.sqrt(2 * s))
        x = x + drift * p + np.sqrt(s / 2) * fp
        rows.append(np.sqrt(k) * x + ez / np.sqrt(s))
        p = p + kick * x + np.sqrt(s * k / 4) * fz
    matrix = np.stack(rows)
    noise = matrix[:, :-1]
    return matrix[:, -1], noise @ noise.T


def dense_cost(source, comparison, observed):
    """Forward KL, log density ratio and source Mahalanobis square."""
    n = len(observed)
    mu, cov = source[0][:n], source[1][:n, :n]
    other, alt = comparison[0][:n], comparison[1][:n, :n]
    delta = mu - other
    logdet = np.linalg.slogdet(alt)[1] - np.linalg.slogdet(cov)[1]
    kl = 0.5 * (
        logdet
        - n
        + np.trace(np.linalg.solve(alt, cov))
        + delta @ np.linalg.solve(alt, delta)
    )
    error, residual = observed - mu, observed - other
    chi = error @ np.linalg.solve(cov, error)
    ratio = 0.5 * (logdet + residual @ np.linalg.solve(alt, residual) - chi)
    return kl, ratio, chi


def test_rotation_matches_exact_propagator():
    frequencies = np.array([0.0, 0.037, 0.8, 1.7, 3.0])
    kick, drift = record_law.rotation(frequencies)
    for w, a, b in zip(frequencies, kick, drift, strict=True):
        half = np.array([[1.0, 0.0], [a, 1.0]])
        full = half @ np.array([[1.0, b], [0.0, 1.0]]) @ half
        c, s = np.cos(w / 3), np.sin(w / 3)
        target = np.array([[c, s / w if w else 1 / 3], [-w * s, c]])
        np.testing.assert_allclose(full, target, atol=5e-15, rtol=5e-15)


@pytest.mark.parametrize("kind", ["wave", "identity", "same"])
@pytest.mark.parametrize("strength", [1 / 12, 1 / 3])
def test_path_against_dense_joint_law(kind, strength):
    k = np.array([0.04, 0.81, 6.0])
    source = (-k / 6, np.full_like(k, 1 / 3))
    alt = {
        "wave": record_law.rotation(np.array([0.25, 1.0, 2.7])),
        "identity": (np.zeros_like(k), np.zeros_like(k)),
        "same": source,
    }[kind]
    rng = np.random.default_rng(42)
    tmax = 6
    records = rng.normal(0.0, 3.0, (tmax, len(k), 3))
    drive = rng.normal(0.0, 2.0, (tmax, len(k)))
    # Include a mode without impulses as an independent covariance control.
    drive[:, 0] = 0
    scores = record_law.path(k, strength, *records.transpose(2, 0, 1), drive, alt)
    assert scores.shape == (tmax, len(k), 3)
    for i, value in enumerate(k):

        def law(coeff):
            return dense_law(value, strength, drive[:, i], coeff[0][i], coeff[1][i])

        first, second = law(source), law(alt)
        for t in range(1, tmax + 1):
            target = dense_cost(first, second, records[:t, i].ravel())
            np.testing.assert_allclose(scores[t - 1, i], target, rtol=1e-11, atol=1e-11)
    assert np.all(np.diff(scores[..., 0], axis=0) >= -1e-12)
    if kind == "same":
        np.testing.assert_allclose(scores[..., :2], 0.0, rtol=0.0, atol=1e-13)
    else:
        assert scores[-1, 1, 0] > 1e-6
