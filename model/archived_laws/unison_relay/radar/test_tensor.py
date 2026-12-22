"""Independent coordinate-curvature check of the conditional optical metrics."""

import numpy as np

from .optical import tensor


def _einstein(t, chi, q, eta):
    """Construct a² G in an orthonormal frame directly from the four-metric."""
    a = 0.95 / (np.sqrt(3) / 2)
    point = np.array([t, chi, 0.91, 0.33])
    axes = np.eye(4)

    def metric(z):
        time, r, theta, _ = z
        u = np.cos(r)
        f = 1 + q * (u - 0.5) + eta * (time / 18) * (1 - u) * (u - 0.5) ** 2
        radius = a * np.sin(r)
        return np.array([-1, a**2, radius**2, (radius * np.sin(theta)) ** 2]) / f**2

    def connection(z):
        # Complex-step derivatives of the diagonal metric, then Γ^k_ij.
        dg = np.array([np.diag(metric(z + 1e-20j * e).imag / 1e-20) for e in axes])
        lower = dg.transpose(2, 0, 1) + dg.transpose(2, 1, 0) - dg
        return lower / (2 * metric(z)[:, None, None])

    # Differentiate the connection with a fourth-order central stencil.
    h = 0.0002
    dc = np.array(
        [
            (
                connection(point - 2 * e)
                - 8 * connection(point - e)
                + 8 * connection(point + e)
                - connection(point + 2 * e)
            )
            / (12 * h)
            for e in h * axes
        ]
    )
    c = connection(point)
    ricci = (
        np.einsum("kkij->ij", dc)
        - np.einsum("jkik->ij", dc)
        + np.einsum("kkl,lij->ij", c, c)
        - np.einsum("kjl,lik->ij", c, c)
    )
    g = metric(point)
    scalar = np.sum(np.diag(ricci) / g)
    return a**2 * (ricci - 0.5 * scalar * np.diag(g)) / np.sqrt(abs(np.outer(g, g)))


def test_optical_einstein_tensor():
    # Avoid the polar coordinate singularity. Point samples only check the
    # analytic energy bounds and matching conditions for regressions.
    for q in (0, 1 / (1 + np.sqrt(3.25))):
        for eta in (-0.01, 0, 0.01):
            for t in (-18, 0, 18):
                for chi in (0.24, 0.59, 0.89, np.pi / 3):
                    rho, radial, tangent, flux = tensor(t, chi, q, eta)
                    expected = np.diag([rho, radial, tangent, tangent])
                    expected[0, 1] = expected[1, 0] = flux
                    np.testing.assert_allclose(
                        _einstein(t, chi, q, eta), expected, rtol=0, atol=3e-9
                    )
                    assert rho > max(abs(radial), abs(tangent)) + 2 * abs(flux)
                    if eta == 0:
                        assert abs(radial - tangent) < 1e-12
                        assert abs(flux) < 1e-12
                        assert abs(rho - 3 * ((1 - q / 2) ** 2 - q**2)) < 1e-12
                        if q:
                            assert radial >= -1e-12
                    if chi == np.pi / 3:
                        assert abs(radial - (0 if q else -1)) < 1e-12
                        assert abs(flux) < 1e-12
