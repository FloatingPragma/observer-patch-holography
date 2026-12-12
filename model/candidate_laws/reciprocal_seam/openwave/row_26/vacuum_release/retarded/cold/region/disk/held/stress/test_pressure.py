"""Pressure from actual return bookings and independent moving-wave records."""

from fractions import Fraction
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as tours,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.stress import (
    pressure as p,
)

AX = np.array(p.AXES)
B = np.array([[1.0, 0.0], [0.5, np.sqrt(3) / 2]])
C2 = 1 / 6


def other(a, b):
    return np.roll(a, tuple(-b), axis=(0, 1))


def forward(q, flux):
    e = np.array([other(q, b) - q for b in AX])
    d = sum(other(q, b) + other(q, -b) - 2 * q for b in AX)
    next_flux = flux + d / 3
    # A sum of positive squares, independent of the current computation.
    density = (
        2 / 3 * flux**2
        + 0.5 * sum((other(q, b) - q + flux / 3) ** 2 for b in np.vstack((AX, -AX)))
    ) / 108
    return q + next_flux / 3, next_flux, e, density


def momentum(e, flux):
    strength = -(e * np.array([flux + other(flux, b) for b in AX])) / 54
    vector = strength.sum(axis=(1, 2)) @ AX @ B
    return strength, vector


def test_continuity():
    rng = np.random.default_rng(26)
    q, f = rng.normal(size=(2, 15, 15))
    for _ in range(9):
        t, g, e, w = forward(q, f)
        r, b, h, v = forward(t, g)
        before, old = momentum(e, f)
        middle, mid = momentum(e, g)
        after, new = momentum(h, g)
        np.testing.assert_allclose(mid, old, atol=2e-14)
        np.testing.assert_allclose(new, old, atol=2e-14)
        out = (middle + after) * C2 / 2
        balance = sum(
            other(row, -axis) - row for row, axis in zip(out, AX, strict=True)
        )
        np.testing.assert_allclose(v - w, balance, atol=5e-16)
        q, f = r, b


def test_clock():
    # Two quadratures, three oblique wave numbers and a held frequency derivative.
    n = 36
    xy = np.mgrid[:n, :n].transpose(1, 2, 0) @ B

    def angle(k):
        L = 4 * sum(np.sin((AX @ B @ k) / 2) ** 2)
        return 2 * np.arcsin(np.sqrt(L) / 6)

    for pair in [[1, 0], [-5, 2], [14, 9]]:
        k = np.linalg.solve(B, np.array(pair) * 2 * np.pi / n)
        phase = xy @ k
        q = np.cos(phase)
        flux = 3 * (q - np.cos(phase + angle(k)))
        t, g, e, w = forward(q, flux)
        np.testing.assert_allclose(t, np.cos(phase - angle(k)), atol=3e-14)
        velocity = C2 * momentum(e, flux)[1] / w.sum()
        eps = 1e-5 * np.eye(2)
        slope = [(angle(k + r) - angle(k - r)) / (2e-5) for r in eps]
        np.testing.assert_allclose(velocity, slope, atol=2e-10, rtol=0)


def test_native_return_and_controls():
    saved = json.loads((p.HERE / "readings.json").read_bytes())
    assert saved == p.run()
    f = tours.lap({(0, 0): 1})
    reverse = {z: -k for z, k in f.items()}
    correction = tours.audit(
        reverse, before=tours.boundary(f), magnetic={z: 3 * k for z, k in f.items()}
    )
    assert Fraction(correction["work"]) == 0
    inverse = p.example({(0, 0): -1})
    for name in ["pressure", "support", "spread"]:
        assert inverse[name] == saved["central"][name]
    # Reconstruct the impulse from independently oriented actual seam currents.
    tensor = np.zeros((2, 2))
    for seam, value in tours.boundary(reverse).items():
        if not value:
            continue
        sides = []
        for v in tours.V:
            a = np.array(seam[0]) - v
            if not (a % 3).any():
                site = tuple(a // 3)
                m = tours.boundary({site: 1}).get(seam, 0)
                if m:
                    sides.append((m, site))
        (minus, i), (plus, j) = sorted(sides)
        assert (minus, plus) == (-1, 1)
        x, y = np.array([i, j]) @ B
        force = -(f.get(i, 0) + f.get(j, 0)) * value * (y - x) / 18
        tensor += np.outer((x + y) / 2, force)
    np.testing.assert_allclose(tensor, -3.5 * np.eye(2), atol=1e-14)
    assert saved["central"]["miss_one_return"][0][0] == "5/12"
    assert saved["central"]["site_trace_fraction"] == "-5/21"


def test_fixed_flux_virtual_work():
    # Change opposite edge shares before inspecting the pressure. This is a
    # readout of the area-weighted Hamiltonian at fixed integrated flux.
    x, i, j, D, L, _ = p.chart()
    F = L @ np.all(x == 0, axis=1).astype(int)
    normals = (x[j] - x[i]) @ B
    normal_speed = (
        (np.random.default_rng(26).normal(size=normals.shape)) * normals
    ).sum(axis=1)
    delta = -D.T @ normal_speed * (2 / 3)

    def cost(t):
        return (F * F / (12 * (1 + t * delta))).sum()

    dt = 1e-6
    work = (cost(-dt) - cost(dt)) / (2 * dt)
    signed = (F[i] + F[j]) * (F[i] - F[j]) / 18
    np.testing.assert_allclose(work, signed @ normal_speed, atol=1e-9)
