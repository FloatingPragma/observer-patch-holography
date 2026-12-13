"""Verify the detector records and independent reconstructions."""

from fractions import Fraction
from pathlib import Path
import json

import numpy as np
import pytest

from ...runner import check
from . import (
    area,
    balance,
    energy,
    flight,
    histories,
    lines,
    range_check,
    retention,
    vacuum,
)


def fixed(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


@pytest.mark.parametrize(
    "module", [flight, balance, histories, lines, area, retention, energy, range_check]
)
def test_replay(module):
    check(module.read(), fixed(module))


def test_gram():
    f, mean = vacuum.bank(4)
    bank = np.vstack((f[:-1, :2].reshape(8, 26), f[-1, 2]))
    h, mu = histories.kernel(4)
    np.testing.assert_allclose(bank.conj() @ bank.T, h, rtol=0, atol=1e-12)
    np.testing.assert_allclose(mean[:-1, :2].reshape(8), mu, rtol=0, atol=1e-12)
    assert max(abs(h.imag.flat[:])) > 1
    assert abs(h[0, 1].imag) < 1e-13


def test_flight():
    joint = fixed(flight)["cases"]["joint"]
    earlier = fixed(flight)["cases"]["symmetric"]
    cases = flight.run(*vacuum.bank(4), "joint", 6)
    for a, b in zip(cases, joint, strict=True):
        for key in a["location"]:
            np.testing.assert_allclose(
                a["location"][key], b["location"][key], rtol=0, atol=1e-8
            )
            assert abs(a["receiver"][key] - b["receiver"][key]) < 1e-8
    assert (
        joint[2]["location"]["strict"][0] - earlier[2]["location"]["strict"][0] > 0.0069
    )
    assert abs(joint[0]["receiver"]["sharp"] + 0.01251574) < 1e-8
    assert joint[3]["receiver_bound"] < 8.5e-6


def test_mixing():
    obs = fixed(balance)
    for j, control in zip(obs["joint"], obs["symmetric"], strict=True):
        np.testing.assert_allclose(control["means"], 1 / 3, rtol=0, atol=1e-11)
        for name in ("even", "odd"):
            np.testing.assert_allclose(np.sum(j[name], axis=0), 1, rtol=0, atol=1e-12)
    assert abs(obs["joint"][0]["departures"][0][0]) < 1e-12
    assert obs["joint"][1]["departures"][0][0] > 3e-5
    end = obs["joint"][-1]
    assert end["departures"][0][0] + end["probability_error"] < -0.009
    assert end["departures"][2][2] - end["probability_error"] > 0.0003


def test_recover_from_electric_only():
    _, _, _, areas, k, axes, _, _, _ = vacuum.modes()
    # Regenerate the canonical signed axes from just the oriented face convention.
    c, _, _, _, _, _, _, _, _ = vacuum.modes()
    matrix = np.zeros((105, 27))
    for j, face in enumerate(c.curl):
        for i, w in face.items():
            matrix[i, j] = w
    u = matrix / np.sqrt(areas) @ axes
    signs = np.sign(u[np.argmax(abs(u), axis=0), np.arange(26)])
    back = np.sqrt(areas)[:, None] * axes * signs
    for obs in fixed(area)["readings"].values():
        matrices = []
        for row in obs["electric_lower_triangles"]:
            x = np.zeros((26, 26))
            x[np.tril_indices(len(x))] = row
            matrices.append(x + np.tril(x, -1).T)
        z, held = area.reconstruct(k / 9, matrices[:4])
        np.testing.assert_allclose(held, matrices[4], rtol=0, atol=2e-10)
        np.testing.assert_allclose(
            np.diag(back @ z @ back.T) / 108, obs["derivative"], rtol=0, atol=1e-11
        )
    # Propagate the held charges directly without the mode reduction.
    _, sites, c, areas, _, _, _, _, e = vacuum.modes()
    field = np.tile(e[:, None], (1, 2))
    field[sites[0], 1] += 3
    flux = np.zeros((len(areas), 2))
    for _ in range(4):
        flux -= c.T @ field / 3
        field += c @ (flux / areas[:, None]) / 3
    np.testing.assert_allclose(
        (flux[:, 1] ** 2 - flux[:, 0] ** 2) / 216,
        fixed(area)["readings"]["parked"]["derivative"],
        rtol=0,
        atol=1e-11,
    )


def test_retention():
    data = fixed(retention)
    for layout in data["layouts"]:
        assert len(layout["rows"]) == 4
        for row in layout["rows"]:
            a, b, c = map(Fraction, row["deficits"])
            assert Fraction(row["upper"]) == Fraction(3, 8) + a + b / 4 + c
            assert Fraction(row["upper"]) < Fraction(3863, 10000)


def test_single_contact():
    record = fixed(energy)
    result = record["heating"]
    assert record["mixed"] > result["floor"] > 0
    assert abs(record["mixed"] - result["change"]) < 1e-12
    # Integrate the two-level matrix without using the analytic transition kernel.
    from scipy.linalg import expm
    from scipy.special import roots_hermitenorm

    x, w = roots_hermitenorm(16)
    t, weights = np.polynomial.legendre.leggauss(12)
    value = 0.0
    for pos, weight in zip(x, w, strict=True):
        y = pos * np.sqrt(result["variance"])
        h = np.diag([y * y, (y + 3) ** 2]) / 108 + np.pi / 4 * np.array(
            [[1, -1], [-1, 1]]
        )

        def project(duration, h=h):
            u = expm(-1j * duration * h)
            return np.outer(u[1].conj(), u[1])

        dwell = sum(
            b * project(a) for a, b in zip((t + 1) / 2, weights / 2, strict=True)
        )
        value += weight * np.trace(dwell @ (dwell - project(1))).real / 2
    assert abs(result["diagonal"] * value / (12 * sum(w)) - record["mixed"]) < 1e-12
    # Single exchange on a true bridge does balance electric and exchange prices.
    from ...dynamics import Sector

    z = Sector(((0, 16),), {0: 5, 16: 4}, (0,))
    v = z.evolve(1)
    assert abs(abs(v[1]) ** 2 / 12 + np.pi / 4 * (abs(v[0] - v[1]) ** 2 - 1)) < 1e-13
    for arm, rows in record["arms"].items():
        for estimate, seen in zip(rows, fixed(flight)["cases"]["joint"], strict=True):
            np.testing.assert_allclose(
                estimate["lower"], seen["location"][arm], rtol=0, atol=1e-12
            )


def test_interpolation():
    record = fixed(range_check)
    assert record["receiver"] == [6, 20]
    assert Fraction(record["powers_1_to_12"][0]) == 0
    assert Fraction(record["powers_1_to_12"][1]) == Fraction(-2, 135)
    assert record["phase_contrast"] > 0.00033
