"""Detector controls for observer access and three-site comparisons."""

import json

import numpy as np
import pytest

from . import comparisons, sky, surface
from .currents import ratio
from .exchange import HERE


def test_triplet_transport_is_scalar():
    t = comparisons.routing()
    assert abs(t[0, 0]) > 0.1
    np.testing.assert_allclose(t, np.eye(3) * t[0, 0], atol=1e-14)
    # Control with a supplied noncommuting pair of colour turns.
    u = np.diag([1j, -1j, 1])
    v = np.array([[0, 1j, 0], [1j, 0, 0], [0, 0, 1]])
    assert np.linalg.det(u) == np.linalg.det(v) == 1
    assert np.trace((u @ v).conj().T @ v @ u) / 3 == pytest.approx(-1 / 3)


def test_contact_order_on_multiplicities():
    forward = comparisons.sweep(False)
    reverse = comparisons.sweep(True)
    d = forward - reverse
    np.testing.assert_allclose(
        d.conj().T @ d, 0.75 * (np.eye(3) - np.ones((3, 3)) / 3), atol=1e-14
    )
    readings = comparisons.read()
    assert readings["last_forward"] == pytest.approx(1 / 4)
    assert readings["last_reverse"] == pytest.approx(0)
    assert readings["mixed_plus"] == pytest.approx(13 / 16)
    assert readings["symmetric_plus"] == pytest.approx(1)


def test_empty_reader_and_reflection():
    assert ratio(0.4, 24, 16, control=True)["measured"] == 1
    from .currents import pulse

    def at(x):
        return pulse(x, [1, 1, -1, -1], 0.4, 24, 16)

    x = np.array([0, 1, 3, 4])
    np.testing.assert_allclose(at(-x), -at(x).conj(), atol=1e-14)


def test_surface_routes_and_plane():
    stored = json.loads((HERE / "surface.json").read_text())
    for chart in stored["charts"]:
        assert chart["direct"] == pytest.approx(chart["via"])
        assert chart["flipped"] > 2 * chart["direct"]
    for reference in stored["planar"]:
        actual = surface.triangle(reference["inverse_spacing"])
        np.testing.assert_allclose(actual["current"], reference["current"], atol=1e-12)
        assert actual["variance"] == pytest.approx(reference["variance"], abs=1e-12)
    assert abs(actual["variance"] - actual["limit"]) < 2e-5
    np.testing.assert_allclose(actual["current"], np.eye(2) / 2, atol=0.0005)


def test_tetrahedral_bearings_and_held_delays():
    bearings = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    position = np.array([1.25, -0.5, 2])
    offsets = bearings @ position - 7
    x = sky.from_delays(offsets)
    np.testing.assert_allclose(x, [7, *position], atol=1e-14)
    _, directions = sky.channels(5)
    weight = directions * [-1, 1, 1, 1]
    predicted = weight @ x
    np.testing.assert_allclose(predicted, directions[:, 1:] @ position - 7, atol=1e-14)
    bad = sky.from_delays(offsets[[0, 2, 1, 3]])
    assert np.max(abs(weight @ bad - predicted)) > 1


def test_boost_and_anisotropic_covariance():
    a = sky.read(12)
    assert a["rays"] == 288
    assert a["residual"] < 1e-14
    assert a["omit_weight"] > 0.18
    r = 0.6
    assert a["longitudinal"] == pytest.approx(
        1 / (np.pi**2 * (1 + r * r) ** 2), abs=1e-10
    )
    assert a["transverse"] == pytest.approx(
        (1 - r * r) / (np.pi**2 * (1 + r * r) ** 3), abs=1e-10
    )
    assert sky.read(48)["retained_fraction"] == pytest.approx(27 / 32, abs=0.003)


def test_inverse_on_a_band_and_unread_surface_mode():
    # Real spacetime smearing permits arbitrary complex weights on the positive
    # cone. Reflection fixes the values on the negative cone.
    weights, rays = sky.channels(6)
    n = rays[:, 1:]
    first = np.cross(n, [0, 0, 1])
    first /= np.linalg.norm(first, axis=1)[:, None]
    basis = np.stack([first, np.cross(n, first)], axis=1)
    rng = np.random.default_rng(18)
    shape = (len(weights), 2)
    g = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    for k in (0.2, 1, 7):
        factor = 1j * k / (4 * np.pi**1.5)
        f = np.einsum("jld,jl->jd", basis, g) / factor
        projected = factor * np.einsum("jld,jd->jl", basis, f)
        np.testing.assert_allclose(projected, g, atol=2e-14)
        # Check the measured electric covariance by a separate polarization sum.
        coeff = np.sum(abs(f) ** 2, axis=1) - abs(np.sum(n * f, axis=1)) ** 2
        expected = (weights @ coeff) * k**3 / (16 * np.pi**3)
        assert expected == pytest.approx(weights @ np.sum(abs(g) ** 2, axis=1) * k)
    angle = np.arange(16) * (np.pi / 8)
    filters = np.stack(
        [np.ones(16) / np.sqrt(2), np.cos(2 * angle), np.sin(2 * angle)]
    ) / np.sqrt(np.pi)
    gram = filters @ filters.T * np.pi / 8
    np.testing.assert_allclose(gram, np.eye(3), atol=1e-14)


def test_two_observers_compare_the_same_writes():
    from . import record

    stored = json.loads((HERE / "record.json").read_text())
    a, b = record.frames(stored["order"])
    # The agreement holds for every possible set of pointer outcomes.
    np.testing.assert_allclose(a, b, atol=2e-16, rtol=0)
    outcome = record.compare(stored["records"], stored["order"])
    for key, value in outcome.items():
        assert value == pytest.approx(stored[key], abs=1e-14)
    assert (
        abs(outcome["predicted_by_a"] - outcome["wrong_origin"])
        > 2 * outcome["rounding_bound"]
    )
    assert outcome["predicted_by_a"] == pytest.approx(
        outcome["recovered_by_b"], abs=1e-14
    )
