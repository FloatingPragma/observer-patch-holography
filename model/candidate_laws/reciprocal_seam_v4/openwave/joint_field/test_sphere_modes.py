"""Count-one face moments by direct integration, independent of the oscillator cutoff."""

from hashlib import sha256

import numpy as np
from scipy.linalg import expm_frechet
from scipy.special import roots_hermitenorm

from . import sphere_field as sf


def test_collider_faces():
    # Independent Collider science/sphere_vacuum chart.build(chart.wiring(3))
    # at seed 2026120113. Seam owner and peer, C and 6*area in C row order.
    # Map both moment rows q,pbar (both axes for covariance) with this swap.
    chart, link, _ = sf.sphere_input.prepare()
    assert link == (84, 87) and chart.index[link] == 123
    assert chart.sides[123] == ((40, 1), (41, -1))
    out, _ = sf.coordinates(chart, 123)
    order = np.arange(395)
    order[[11, 12]] = [12, 11]
    area6 = 6 * out["area"][order]
    np.testing.assert_allclose(area6, np.rint(area6), atol=1e-12, rtol=0)
    assert sha256(out["seams"].astype("<i4").tobytes()).hexdigest() == (
        "aaa507e085426182e612a3535235ae827f29cb4b4b7373fb7b937a3c9bc4949b"
    )
    assert sha256(out["curl"][:, order].astype("i1").tobytes()).hexdigest() == (
        "ea4226d01c3e5afec137310e0adec4e766316a5b6b82a5a7fed0d681cd7f71b6"
    )
    assert sha256(np.rint(area6).astype("<i4").tobytes()).hexdigest() == (
        "430eb5f97d2f4c96c8091bb4366011b000382597c761c00a404dbd3dde75792e"
    )


def _face_response(out):
    # SVD of the full curl, independently of the release's QR and rotations.
    # Only one vacuum direction enters the first pulse. Vacuum corrections
    # from the orthogonal directions vanish after subtracting the reference.
    h = 1 / 3
    c, area = out["curl"], out["area"]
    root = np.sqrt(area)
    _, sv, vh = np.linalg.svd(c / root, full_matrices=False)
    assert sv[-1] < 1e-12 < sv[-2]
    v, lam = vh[:-1].T, sv[:-1] ** 2
    nu = np.sqrt(lam * (1 - h**2 * lam / 4))
    sample = (c[123] / root) @ v
    a = sample * np.sqrt(18 / (2 * nu))
    sigma = np.linalg.norm(a)
    direction = a / sigma
    # Columns multiply the vacuum quadratures z,p with [z,p]=2i.
    q = np.zeros((len(area), 2))
    q[:, 0] = (v @ (direction / np.sqrt(2 * nu))) / root
    lap = c.T @ c
    raw = h / 2 * (lap @ q)
    raw[:, 1] = root * (v @ (direction * np.sqrt(nu / 2)))
    raw -= h * (lap @ q)
    q += h * raw / area[:, None]
    # A +3 write changes the final q but leaves the raw magnetic flux alone.
    jump = (3 / np.sqrt(18)) * (v @ (sample / lam)) / root
    q = np.column_stack([q, jump])
    pbar = np.column_stack([raw, np.zeros_like(jump)]) - h / 2 * (lap @ q)
    return sigma, np.vstack([q, pbar])


def _moments(mu, sigma, g, degree):
    # Integrate the exact two-place propagator and its derivative in the
    # standard normal coordinate z. Acting on exp(-z²/4) times the output
    # column psi, p gives i(z psi - 2 psi'). No occupation basis is used.
    nodes, weights = roots_hermitenorm(degree)
    tip = np.diag([0, 1])
    swap = np.array([[0, 1], [1, 0]])
    inputs = np.array([[1, 0], [0, 1], [1, -1], [1, 1]], float)
    inputs[2:] /= np.sqrt(2)
    totals = np.zeros((4, 5, 5))
    for z, w in zip(nodes, weights, strict=True):
        gen = g * (np.eye(2) - swap) + (9 + 6 * (mu + sigma * z)) / 108 * tip
        u, du = expm_frechet(-1j * gen, -1j * (sigma / 18) * tip)
        for j, state in enumerate(inputs):
            psi = u @ state
            ppsi = 1j * (z * psi - 2 * (du @ state))
            y = np.column_stack([psi, z * psi, ppsi, tip @ psi, swap @ psi])
            totals[j] += w / np.sqrt(2 * np.pi) * (y.conj().T @ y).real
    return np.concatenate([totals, totals[:2].mean(axis=0, keepdims=True)])


def test_first_face_moments():
    out = sf.export()
    sigma, response = _face_response(out)
    mu = out["background"][123]

    def quadrature(degree):
        moving = _moments(mu, sigma, np.pi / 4, degree)
        parked = _moments(mu, sigma, 0, degree)[-1:]
        return np.concatenate([moving, parked])

    raw = quadrature(24)
    np.testing.assert_allclose(raw, quadrature(12), atol=2e-13, rtol=0)
    factors = sf.face_factors(out, 1)
    for j, name in enumerate(("sharp", "other", "strict", "plus", "mixed", "parked")):
        assert out["arms"][j] == name
        assert abs(raw[j, 0, 4] - out["exchange"][1, j]) < 2e-12
        mean = raw[j, 0, 1:4]
        assert abs(mean[2] - out["mean"][1, j, -1]) < 2e-12
        cov = raw[j, 1:4, 1:4] - np.outer(mean, mean) - np.diag([1, 1, 0])
        expected = response @ cov @ response.T
        observed = factors @ out["cov_change"][1, j] @ factors.T
        np.testing.assert_allclose(
            response @ mean, factors @ out["mean"][1, j], atol=2e-11, rtol=0
        )
        np.testing.assert_allclose(expected, observed, atol=2e-11, rtol=0)
        if name in ("sharp", "mixed"):
            assert np.max(np.abs(expected[:395, 395:])) > 1e-6
