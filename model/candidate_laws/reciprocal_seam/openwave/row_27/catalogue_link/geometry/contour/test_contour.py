"""Independent integrations and controls for the supplied metric only."""

from fractions import Fraction as Q
import json
from math import log, pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from sympy import Function, diff, symbols

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.contour import (
    read as c,
)


def receipt():
    return json.loads((c.HERE / "readings.json").read_text())


def sample():
    return np.array(
        [[float(Q(v)) for v in atom] for atom in receipt()["signed_atoms_w_x_y_z"]]
    )


def test_receipt():
    assert c.run(prior=False) == receipt()


def test_integrated_ray_and_probe():
    # Find both endpoint slopes from the ray equation with fixed endpoints.
    # Break the line of sight into unit panels, with separate lapse and turn.
    atoms = sample()
    n, w = leggauss(20)
    L = c.L
    z = np.arange(-L, L)[:, None] + (n + 1) / 2
    data = receipt()["supplied_positions"]
    for r in (2, 4):
        for sign, record in zip((1, -1), data["rings"][str(r)]["paths"], strict=True):
            rate, delay, slope_a, slope_b = 0, 0, 0, 0
            for m, x, y, h in atoms:
                b = r - sign * x
                d = np.sqrt(b * b + y * y + (z - h) ** 2)
                rate -= m / (b * b + y * y + (L + h) ** 2) ** 0.5
                delay += np.sum(m * w / d)
                angular_accel = -2 * m * b / d**3
                slope_a -= np.sum((L - z) * angular_accel * w) / (4 * L)
                slope_b += np.sum((z + L) * angular_accel * w) / (4 * L)
            assert slope_a > 0 > slope_b
            for key, v in (
                ("proper_return", 2 * delay + 4 * L * rate),
                ("inward", slope_a - slope_b),
            ):
                lo, hi = record[key]
                assert lo - 0.001 < v * c.SCALE < hi + 0.001
    # A held clock at a nearby radius predicts the release by its rate gradient.
    for sign, bounds in zip((1, -1), data["inward_release"], strict=True):

        def rate(r):
            return -sum(
                m / ((sign * r - x) ** 2 + y * y + z * z) ** 0.5 for m, x, y, z in atoms
            )

        e = 1e-4
        v = (rate(8 + e) - rate(8 - e)) / (2 * e)
        assert abs(v - sum(bounds) / (2 * c.SCALE)) < 1e-12


def test_annulus_and_cap_integral():
    # Independent disk integral of the cap's mean curvature in physical units.
    atoms = sample()
    theta = np.arange(128) * (2 * pi / 128)
    cos, sin = np.cos(theta), np.sin(theta)
    n, w = leggauss(24)
    W = 25 / 1224

    def cap(r):
        t = (n[:, None] + 1) * r / 2
        trace = np.zeros((len(t), len(theta)))
        for m, x, y, z in atoms:
            b = (t * cos - x) ** 2 + (t * sin - y) ** 2
            for h in (16 - z, 16 + z):
                trace -= 2 * m * h / (h * h + b) ** 1.5
        return 2 * pi * (w @ np.mean(t * trace, axis=1)) * r / 2

    def ring(r):
        gradient, delay = 0, 0
        for m, x, y, z in atoms:
            b = (r * cos - x) ** 2 + (r * sin - y) ** 2
            for h in (16 - z, 16 + z):
                gradient += (
                    2 * m * (r - x * cos - y * sin) * h / (b * np.sqrt(h * h + b))
                )
                delay += 2 * m * np.arcsinh(h / np.sqrt(b))
        raw = 2 * pi * r * np.mean(gradient)
        assert abs(raw - 8 * pi * W - cap(r)) < 1e-12
        assert abs(raw - 8 * pi * W) > 0.001
        return np.mean(delay)

    value = 2 * (ring(2) - ring(4))
    end = sum(k * cap(3 + t) / (3 + t) for t, k in zip(n, w, strict=True)) / pi
    assert -0.01 < end < -0.0001
    assert abs(value - 8 * W * log(2) - end) < 1e-12


def test_gauge_and_false_turn():
    # Symbolic linear Ricci check, allowing arbitrary stationary shift.
    t, x, y, z = symbols("t x y z")
    v = [t, x, y, z]
    g = [-1, 1, 1, 1]

    def h(i, j):
        return Function(f"h{min(i, j)}{max(i, j)}")(x, y, z)

    def ric(i, j):
        return (
            sum(
                g[a]
                * (
                    diff(h(a, i), u, v[j])
                    + diff(h(a, j), u, v[i])
                    - diff(h(i, j), u, u)
                    - diff(h(a, a), v[i], v[j])
                )
                for a, u in enumerate(v)
            )
            / 2
        )

    def lap(f):
        return diff(f, x, 2) + diff(f, y, 2)

    def cap(q):
        return diff(q(1, 1) + q(2, 2), z) / 2 - diff(q(1, 3), x) - diff(q(2, 3), y)

    assert (
        ric(0, 0) + ric(3, 3) + lap(h(0, 0) + h(3, 3)) / 2 + diff(cap(h), z)
    ).expand() == 0
    u = [Function(f"u{i}")(x, y, z) for i in range(4)]

    def moved(i, j):
        return h(i, j) - diff(u[i], v[j]) - diff(u[j], v[i])

    assert (cap(moved) - lap(u[3]) - cap(h)).expand() == 0
    assert (
        moved(0, 0) + moved(3, 3) + 2 * diff(u[3], z) - h(0, 0) - h(3, 3)
    ).expand() == 0
    # Flat field with a bowed upper station sheet supplies both signs.
    bow = -(x * x + y * y)
    assert -lap(bow) == 4
    assert -diff(bow, x).subs(x, 2) == 4
    assert 2 * (bow.subs({x: 2, y: 0}) - bow.subs({x: 4, y: 0})) == 24
    assert 2 * pi * 2 * 4 - pi * 4 * 4 == 0


def test_three_axes_and_release():
    atoms = sample()
    theta = np.arange(96) * 2 * pi / 96
    cos, sin = np.cos(theta), np.sin(theta)
    n, w = leggauss(24)
    radius = 4
    t = (n[:, None] + 1) * radius / 2
    closed = []
    for axis in range(3):
        inward, trace = 0, 0
        for m, *position in atoms:
            x, y, z = np.roll(position, axis)
            for h in (16 - z, 16 + z):
                b = (radius * cos - x) ** 2 + (radius * sin - y) ** 2
                inward += (
                    2 * m * (radius - x * cos - y * sin) * h / (b * np.sqrt(h * h + b))
                )
                u = (t * cos - x) ** 2 + (t * sin - y) ** 2
                trace -= 2 * m * h / (u + h * h) ** 1.5
        f = 2 * pi * radius * np.mean(inward)
        cap = 2 * pi * (w @ np.mean(t * trace, axis=1)) * radius / 2
        closed.append(f - cap)
    # The release integral samples directions on a separate sphere.
    sphere = 8
    v = np.sqrt(1 - n[:, None] ** 2)
    accel = 0
    for m, x, y, z in atoms:
        b = (x * cos + y * sin) * v + z * n[:, None]
        accel += (
            m
            * (sphere - b)
            / (sphere**2 + x * x + y * y + z * z - 2 * sphere * b) ** 1.5
        )
    release = 2 * pi * sphere**2 * (w @ np.mean(accel, axis=1))
    assert abs(sum(closed) - 2 * release - 16 * pi * 25 / 1224) < 1e-12
    assert abs(release - 4 * pi * 25 / 1224) < 1e-12
