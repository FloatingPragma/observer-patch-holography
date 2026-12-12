"""Native local rotations, conditional reports and the spatial bound."""

from fractions import Fraction
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.rim import (
    spatial as s,
)


def lap(z):
    h = 6 * z
    for a, b in [(1, 0), (0, 1), (1, -1)]:
        for sign in (-1, 1):
            h = h - np.roll(z, (sign * a, sign * b), axis=(0, 1))
    return h


def test_pulse_support_and_moments():
    n = 16
    (X, P, G, v, d), upper = s.lattice(n)
    start = np.zeros_like(X)
    start[:2, 0] = 1
    z = start.copy()
    for expected in (2, 10, 64, 450):
        assert np.sum(start * z) == expected
        z = lap(z)
    phi, cur = np.random.default_rng(26).normal(size=(2, n, n))
    plus = phi - cur / 3
    minus = phi + (cur - lap(phi) / 3) / 3
    r = (3 / 4) ** s.POWER
    smoothed = (phi + r * (plus + minus)) / np.sqrt(2)
    np.testing.assert_allclose((smoothed * start).sum(), (d * phi).sum(), atol=1e-14)
    np.testing.assert_allclose(lap(d) / 18, v, atol=1e-15)
    norm = Fraction(8731, 4096)
    stiffness = Fraction(651077, 65536)
    np.testing.assert_allclose((d * d).sum(), float(norm), atol=1e-14)
    np.testing.assert_allclose((d * lap(d)).sum(), float(stiffness), atol=1e-14)
    assert 9 * norm < Fraction(139, 100) ** 2 * stiffness
    # A single interior projection is enough for the bound.
    price = np.fft.ifft2(np.fft.fft2(d) * np.fft.fft2(P)).real
    one = (d * v).sum() ** 2 / (2 * (d * price).sum())
    assert one <= upper < 1.39 * one


def test_classical_conditional_and_mode_spectrum():
    n = 128
    fields, _ = s.lattice(n)
    X, P, G, delta, d = fields
    row = json.loads((s.HERE / "spatial.json").read_bytes())[0]
    interior = np.argwhere(abs(d) > 1e-8)
    assert len(interior) == 10
    c = np.arange(n)
    x, y = np.meshgrid(
        (c + n // 2) % n - n // 2, (c + n // 2) % n - n // 2, indexing="ij"
    )
    layer = np.minimum.reduce(
        [np.maximum.reduce([abs(x - i), abs(y), abs(x + y - i)]) for i in (0, 1)]
    )
    for r, trial in enumerate(row["rims"], 3):
        exterior = np.argwhere((layer >= 3) & (layer <= r))
        sites = np.vstack([interior, exterior])
        ix = tuple((sites[:, None] - sites[None, :]).transpose(2, 0, 1))
        comm = G[ix]
        cov = P[ix]
        np.testing.assert_allclose(comm[:10, 10:], 0, atol=1e-14)
        np.testing.assert_allclose(delta[tuple(exterior.T)], 0, atol=1e-14)
        q = delta[tuple(interior.T)]
        conditional = cov[:10, :10] - cov[:10, 10:] @ np.linalg.solve(
            cov[10:, 10:], cov[10:, :10]
        )
        loss = (
            q
            @ (np.linalg.solve(conditional, q) - np.linalg.solve(cov[:10, :10], q))
            / 2
        )
        np.testing.assert_allclose(loss, trial["loss"]["P"], atol=1e-14)
        # Independently evaluate the thermal normal form by whitening P.
        R = np.linalg.cholesky(cov)
        Z = np.linalg.solve(comm, R)
        t, U = np.linalg.eigh(Z.T @ X[ix] @ Z)
        nu = np.sqrt(t)
        dx = U.T @ np.linalg.solve(R, delta[tuple(sites.T)])
        slope = (nu * np.log1p(1 / (nu - 0.5))) @ (dx**2) / 2
        np.testing.assert_allclose(slope, trial["joint"]["canonical"], rtol=2e-6)


def test_same_displacement_as_line():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond.line import (
        pulse,
    )

    expected, _ = pulse.weights(s.POWER, 2)
    fields, _ = s.lattice(len(expected))
    np.testing.assert_allclose(fields[4], expected, atol=1e-15)
    exact = pulse.exact(7)
    receipt = json.loads((s.HERE / "readings.json").read_bytes())
    np.testing.assert_allclose(
        [receipt["energy"], receipt["second_moment"]], exact, rtol=2e-11
    )
