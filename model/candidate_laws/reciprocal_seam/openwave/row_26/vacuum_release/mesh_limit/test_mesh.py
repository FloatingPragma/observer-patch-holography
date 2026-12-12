"""Independent finite spectral and continuum checks for the charged release."""

from math import sqrt, pi, cos, sin, exp
import json
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.measure import (
    HERE,
    mesh,
    costs,
    source,
    limits,
)


def test_closed_pencil():
    L, A, local = mesh(8)
    p = source(local, len(A), (1, 2))
    w, b = eigh(L.toarray(), np.diag(A))
    assert abs(w[0]) < 2e-13 and w[1] > 0
    modes = (b[:, 1:].T @ p).reshape(-1, 2, 6)
    weight = 1 / (w[1:] ** 1.5 * np.sqrt(1 - w[1:] / 36))
    for ref in [modes, modes + np.roll(modes, -1, axis=2)]:
        assert np.all(np.isfinite(ref))
    expected = [
        np.einsum("i,ijk,ijk->jk", weight, v, v)
        for v in (modes, modes + np.roll(modes, -1, axis=2))
    ]
    np.testing.assert_allclose(costs(8, (1, 2)), expected, atol=2e-10, rtol=0)


def test_angular_control():
    # Put x=exp(−u/10) in the angular integral. No unbounded range or tail cutoff.
    p = 6 / 5

    def kernel(x):
        d = 1 + x**24 - 2 * x**12 * cos(pi * p)
        return (
            -40
            * p
            * sin(pi * p)
            * x**6
            * (3 + 9 * x**10 + 3 * x**20)
            / (pi * d * (1 + x**10))
        )

    angle, err = quad(kernel, 0, 1, epsabs=2e-13, epsrel=2e-13)
    expected = limits()
    assert err < 1e-11 and abs(expected["angular"] - angle) < 1e-12

    # Neighbour symmetries make the two-edge cost three one-edge costs.
    # Triangular Brillouin torus. Transform each quadrant triangle radially.
    def radial(a):
        def sector(b):
            x, y = pi * a, pi * a * b

            def value(z):
                lam = 4 * (sin(x / 2) ** 2 + sin(z / 2) ** 2 + sin((x - z) / 2) ** 2)
                return a / sqrt(lam * (1 - lam / 36))

            return value(y) + value(-y)

        return quad(sector, 0, 1, epsabs=1e-12)[0]

    two = quad(radial, 0, 1, epsabs=1e-12)[0]
    assert abs(two - 0.543868239371031) < 1e-11
    for q in (0, 1, -3):
        a = q * q / 72
        target = a * exp(-a * two) * sqrt(3) * angle / (4 * pi * 1.5**1.5 * 192)
        assert abs(expected["coefficient"][str(q)]["inward"] - target) < 1e-14


def test_mesh_against_native():
    results = json.loads((HERE / "mesh.json").read_bytes())
    registered = json.loads((HERE.parent / "cone/measurements.json").read_bytes())[
        "spheres"
    ][1]
    assert results["archive_sha256"] == registered["archive_sha256"]
    for i, row in enumerate(results["meshes"][0]["stations"]):
        (native,) = [
            s
            for s in registered["readings"]
            if s["face"] == results["faces_by_range"][i]
        ]
        assert native["depth"] == row["depth"]
        np.testing.assert_allclose(
            row["costs"], [native["costs_one"], native["costs_two"]], rtol=0, atol=6e-9
        )
    for r in results["meshes"]:
        for s in r["stations"]:
            assert s["scaled"]["-3"] > s["scaled"]["1"] > s["scaled"]["0"] == 0
