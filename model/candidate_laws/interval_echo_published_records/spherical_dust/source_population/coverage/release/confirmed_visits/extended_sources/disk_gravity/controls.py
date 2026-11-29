"""Calibrate both signed disk-force instruments on independently specified analytic sources."""

import json
from types import SimpleNamespace

import numpy as np
from scipy.integrate import quad

from .field import annuli, radial_axis
from .gravity import Multipoles, rays


def independent_apertures():
    """Integrate annuli in source-centred polar coordinates for an off-axis receiver."""
    edges = [0.0, 0.7, 1.4, 2.6, 5.0]
    surface = [1.0, 3.0, 0.1, 0.7]
    radii = [0.0, 1.1, 3.7]
    distances = np.asarray([0.0, 0.4, 1.0, 2.9, 6.3, 9.0])
    row = dict(edges=edges, surface_msun_pc2=surface)
    bins, total = annuli(row, np.array(radii), distances)
    errors = []
    for receiver, masses in zip(radii, bins, strict=True):
        for aperture, observed in zip(distances[1:], np.cumsum(masses), strict=True):

            def angle(s):
                if receiver == 0:
                    return 2 * np.pi if s < aperture else 0.0
                c = (receiver**2 + s**2 - aperture**2) / (2 * receiver * s)
                return 2 * np.arccos(np.clip(c, -1, 1))

            expected = 0.0
            for a, b, density in zip(edges[:-1], edges[1:], surface, strict=True):
                breaks = [
                    p
                    for p in (abs(receiver - aperture), receiver + aperture)
                    if a < p < b
                ]
                expected += (
                    1e6
                    * density
                    * quad(
                        lambda s: angle(s) * s,
                        a,
                        b,
                        points=breaks,
                        epsabs=2e-12,
                        epsrel=2e-11,
                    )[0]
                )
            errors.append(abs(expected - observed) / total)
    blank, mass = annuli(
        dict(edges=edges, surface_msun_pc2=[0.0] * 4), np.array(radii), distances
    )
    assert mass == 0 and not blank.any() and max(errors) < 1e-9
    return max(errors)


def miyamoto_nagai(s, z, a, b):
    """Unit-mass density for potential -1/sqrt(s²+(a+sqrt(z²+b²))²)."""
    v = np.hypot(z, b)
    return (
        b
        * b
        * (a * s * s + (a + 3 * v) * (a + v) ** 2)
        / (4 * np.pi * v**3 * (s * s + (a + v) ** 2) ** 2.5)
    )


def analytical_forces():
    R = np.array([0.75, 1.5, 2.5, 4.0, 6.0, 10.0])
    extent = 220.0
    s = radial_axis(extent, 0.043, 0.020, R)
    z = radial_axis(extent, 0.022, 0.020)
    field = SimpleNamespace(
        radius=s,
        height=z,
        shape=(len(s), len(z)),
        row={"edges": [0.0, 4.0]},
        extent=extent,
    )
    multipole = Multipoles(
        field, R, lmax=96, angular=136, radial_step=0.16, order=4, radial_ratio=0.033
    )
    densities = []
    expected = []
    S, Z = s[:, None], z[None, :]
    for a, b in [(0.0, 1.0), (2.0, 0.4)]:
        densities.append(miyamoto_nagai(S, Z, a, b))
        expected.append(R**2 / (R**2 + (a + b) ** 2) ** 1.5)
    # A softened, uniform circular ring has a direct potential and pulls outward inside.
    # Sum translated Plummer densities on source angles, independently differentiate its potential.
    cosines = np.cos((np.arange(384) + 0.5) * 2 * np.pi / 384)
    b = 0.5
    ring = 4.0
    density = np.zeros(field.shape)
    for c in cosines:
        density += (
            3
            * b
            * b
            / (
                4
                * np.pi
                * (S * S + ring * ring - 2 * S * ring * c + Z * Z + b * b) ** 2.5
            )
        )
    densities.append(density / len(cosines))
    direct = (
        R[:, None]
        * (R[:, None] - ring * cosines)
        / (R[:, None] ** 2 + ring**2 - 2 * R[:, None] * ring * cosines + b * b) ** 1.5
    )
    expected.append(direct.mean(axis=1))
    columns = rays(
        field, R, densities, directions=48, azimuths=34, ray_step=0.14, ray_ratio=0.025
    )
    report = {}
    for i, name in enumerate(("sphere", "flat_disk", "ring")):
        target = expected[i]
        series = [multipole.apply(densities[i])[0], columns[:, 0, i] - columns[:, 1, i]]
        errors = [float(np.max(abs(v - target))) for v in series]
        assert all(np.array_equal(np.sign(v), np.sign(target)) for v in series)
        assert max(errors) < 0.002, (name, errors)
        report[name] = dict(
            radius=R.tolist(),
            direct=target.tolist(),
            multipole=series[0].tolist(),
            columns=series[1].tolist(),
            maximum_absolute_errors=errors,
        )
    assert np.all(expected[-1][:3] < 0) and np.all(expected[-1][3:] > 0)
    return report


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                aperture_mass_error_fraction=independent_apertures(),
                forces=analytical_forces(),
            ),
            indent=2,
            allow_nan=False,
        )
    )
