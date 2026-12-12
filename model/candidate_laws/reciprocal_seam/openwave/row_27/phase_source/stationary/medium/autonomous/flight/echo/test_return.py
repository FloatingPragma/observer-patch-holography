"""Independent checks of the backward residue and local record normalization."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight.echo import (
    return_wave as r,
)

DATA = json.loads((r.HERE / "traces.json").read_text())


def test_return_phase_and_angular_factors():
    p = r.p
    # Backward residue with the actual projected lattice symbol.
    x = (p.r.S + 1) / 2
    a = (1 - 1 / p.r.S) / 2
    nu = 0.10
    q = 1e-6
    lam = 4 * (2 * np.sin(q / 2) ** 2 + np.sin(q) ** 2)
    dl = 4 * (np.sin(q) + np.sin(2 * q))
    g = 2 * np.arcsin(p.H * np.sqrt(lam) / 2) / nu
    for d, arm in zip((2, 1), r.paths(nu), strict=True):
        u = (1 - np.exp(1j * q * d)) / lam
        j = g * nu**2 * p.r.P**2 / p.KAPPA * 2 * a * x / (x * x - nu * nu) * u
        reflected = 1j * (1 - np.exp(1j * q * d)) * j / (p.H * dl)
        # Both endpoints are displaced by the seam's midpoint.
        np.testing.assert_allclose(reflected * np.exp(-1j * q * d), arm[0], rtol=2e-9)
    np.testing.assert_allclose(r.clock(), r.hand.X / (2 * np.pi))


def test_centroid_from_phase_derivative():
    for row in DATA["records"]:
        centre, width = row["centre"], row["width"]
        nu = np.linspace(centre - width, centre + width, 10001)
        near, far = r.paths(nu)
        field, delta = (near + np.exp(1j * r.GAP * nu) * far) * r.p.band(
            nu, centre, width
        )

        def moment(m):
            return np.vdot(m, np.gradient(m, nu)).imag / np.vdot(m, m).real

        h = 0.01
        actual = (moment(field + h * delta) - moment(field - h * delta)) / (2 * h)
        np.testing.assert_allclose(actual, row["both"]["clock"], rtol=1e-6)
        # Independent unknown time origins at each station cancel locally.
        estimates = []
        for clock, x in ((19.0, 1.0), (-27.0, r.p.BETA)):
            ref = np.exp(1j * nu * clock)
            estimates.append(np.conj(ref * field) * (ref * delta / x))
        angle = (
            r.p.C
            / (r.p.BETA - 1)
            * (nu @ (estimates[1] - estimates[0]).imag)
            / np.linalg.norm(nu * field) ** 2
        )
        np.testing.assert_allclose(angle, row["both"]["angle"], rtol=1e-9)
        assert row["both"]["angle"] < 0 < row["both"]["cycles"]
        assert row["swapped"]["cycles"] < 0 < row["swapped"]["angle"]
        for key in ("first", "second", "coincident", "identical"):
            assert abs(row[key]["angle"]) < 1e-10
            assert abs(row[key]["cycles"]) < 1e-10
        assert 0 < row["half_second"]["cycles"] < row["both"]["cycles"]
