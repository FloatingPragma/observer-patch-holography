"""Independent checks from the reduced operator and the 90-word preparations."""

import json
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.stress import (
    charge as c,
)

RECORD = json.loads((c.HERE / "readings.json").read_text())
F = c.source.F
H = np.array([[17, -F / 2, 0], [-F / 2, 16, -F / 2], [0, -F / 2, 17]])
D = H - np.diag(np.diag(H))


def test_counts_and_first_moment():
    levels, v = np.linalg.eigh(H)
    Z = np.diag(c.Z)

    def bracket(a, b):
        return a @ b - b @ a

    np.testing.assert_allclose(bracket(Z, bracket(H, Z)), -D, atol=1e-13)
    np.testing.assert_allclose(RECORD["gaps"], np.diff(levels), atol=1e-12, rtol=0)
    for t, age in enumerate([1, 2, 3]):
        evolve = expm(-1j * age * H)
        for k, phase in enumerate(c.PHASE):
            a = evolve @ expm(1j * phase * Z) @ v
            np.testing.assert_allclose(
                abs(a.T) ** 2,
                np.array(RECORD["probabilities"])[k, :, t],
                atol=1e-12,
                rtol=0,
            )
        np.testing.assert_allclose(
            abs(evolve[:, 1]) ** 2, RECORD["calibration"][t], atol=1e-12, rtol=0
        )
    np.testing.assert_allclose(
        RECORD["inferred"], np.diag(v.T @ D @ v), atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(RECORD["predicted"], RECORD["held"], atol=1e-12, rtol=0)
    # Adiabatic following leaves every level unchanged for any pure twist.
    for theta in [0.5, 1.9]:
        gauge = expm(1j * theta * Z)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(gauge @ H @ gauge.conj().T), levels, atol=1e-12, rtol=0
        )
    assert np.linalg.norm(bracket(H, D), 2) > 0.67


def test_same_addresses_and_contrasts():
    h, _, _, edges, labels = c.source.local()
    uniform = np.eye(3)[labels] / np.sqrt(30)
    np.testing.assert_allclose(h @ uniform, uniform @ H, atol=1e-13, rtol=0)
    vals, v = np.linalg.eigh(H)
    psi = uniform @ v
    # Recover the only possible low fraction from the central address alone.
    r = v[1, 2] ** 2 / v[1, 0] ** 2
    row = RECORD["balanced"]
    np.testing.assert_allclose(r, row["low_weight"], atol=1e-12, rtol=0)
    rho = psi @ np.diag([-r, r - 1, 1]) @ psi.T
    assert np.max(abs(rho[labels[:, None] == labels[None, :]])) < 1e-15
    assert np.linalg.norm(h @ rho - rho @ h) < 1e-12
    observed = np.einsum("ijk,kj->i", edges, rho)
    np.testing.assert_allclose(observed, [vals[2] - vals[1]] * 2, atol=1e-12, rtol=0)
    np.testing.assert_allclose(observed, row["charge_signature"], atol=1e-12, rtol=0)
    mu = (rho * h).sum()
    assert abs(mu - (c.source.S - 1)) < 1e-12
    for profile, test in RECORD["profiles"].items():
        if profile in ("active", "common"):
            target = mu
        else:
            R = float(profile)
            target = np.pi * (R - 1 / (4 * R)) * mu
            assert (
                abs(test["equal_W"] + np.pi / (8 * R) * RECORD["equal_W_source"]) < 1e-8
            )
            assert abs(test["equal_D"] + np.pi * (2 * R - 1 / (4 * R)) / 4) < 1e-8
        assert abs(test["equal_addresses"] - target) < 1e-8
    assert (
        max(abs(x / row["predicted_shell"] - 1) for x in row["finite_shell"].values())
        < 0.00055
    )


def test_beat_spectroscopy():
    gap = np.diff(np.linalg.eigvalsh(H))
    for key, trial in RECORD["profiles"].items():
        if key == "active":
            gen = D
        elif key == "common":
            gen = H
        else:
            R = int(key)
            outer = np.pi * (R - 0.25 / R)
            gen = outer * D + (outer + np.pi * R) * np.diag(c.Z**2) / 2

        def line(t):
            return np.diff(np.linalg.eigvalsh(H + t * gen))

        np.testing.assert_allclose(line(0), gap, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            (line(1e-5) - line(-1e-5)) / 2e-5,
            trial["gap_increments"],
            rtol=0,
            atol=1e-8,
        )
    # A trace-preserving perturbation invisible to D has nonzero modular derivative.
    p = np.array([3.0, 2.0, 1.0]) / 6
    d = np.array([0.5, -1.0, 0.5])

    def entropy(t):
        x = p + t * d
        return -(x * np.log(x)).sum()

    assert (
        abs((entropy(1e-5) - entropy(-1e-5)) / 2e-5 - RECORD["modular_at_equal_D"])
        < 1e-8
    )
