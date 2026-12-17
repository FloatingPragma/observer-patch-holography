"""Checks independent of the fitted contact order, home labels and angular frame."""

import json

import numpy as np
import pytest

from . import rail_space as s
from .rail_history import rays
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(s.make())), saved("rail_space"))


def test_direction_alphabet_and_unordered_homes():
    U = alternate()
    raw = saved("rail_interference")
    truth = saved("rail_motion")
    keys = np.array([9, 4, 2, 5, 8, 7, 10, 3, 1, 6, 0])
    r = s.alphabet()
    np.testing.assert_allclose(np.linalg.norm(r, axis=1), np.ones(12), atol=1e-14)
    np.testing.assert_allclose(r.T @ r, 4 * np.eye(3), atol=1e-14)
    for h in ("P", "Q"):
        # Construct the directions independently from all twelve
        # projector responses. The columns may enter in a different order.
        actual = -rays(h)[:, 1:]
        assert (
            np.linalg.norm(r[:, None] - actual[None, :], axis=2).min(axis=1).max()
            < 1e-12
        )
        row = raw["panels"][h]
        row["calibration"] = np.array(row["calibration"])[keys]
        X, data = s.decode_sites(row, raw["unit"], U[keys][:, keys], 1e-4, origin=10)
        target = np.array(truth["survey"]["ranges"])[keys][:, keys]
        np.testing.assert_allclose(s.distances(X), target, atol=1e-12)
        assert data["mutual_floor"] > 0.176
        assert data["code_separation"] > 0.075
        assert abs(np.linalg.det(X[np.argsort(keys)[[1, 2, 7]]])) > 0.47


def test_wrong_carrier_or_frequency():
    U = alternate()
    raw = saved("rail_interference")
    row = raw["panels"]["P"]
    with pytest.raises(ValueError, match="tree"):
        s.tree(U @ U, 1e-4, 0)
    with pytest.raises(ValueError, match="matching contact"):
        s.decode_sites(row, raw["unit"], U, 1e-4, frequency=0.97)
    with pytest.raises(ValueError, match="indistinguishable phases"):
        s.decode_sites(row, raw["unit"], U, 1e-4, frequency=0.0)


def test_spacing_and_angle_checks():
    s0 = saved("rail_space")
    d = saved("rail_interference")
    for h, row in s0["panels"].items():
        q = d["panels"][h]
        # Exact programmable phase on the fitted frame, checked at all
        # frequencies and both signs against the recorded even and odd means.
        x, _, z = np.asarray(row["sites"]).T
        M = np.array(q["calibration"]) / d["unit"]
        e = q["frequency_factor"] * 8 * np.pi / (7 * s.U)
        n = np.arange(1, 4)
        f = np.exp(1j * np.outer(x, e * n / 4))
        g = np.outer(z, e * np.sqrt(1 - (n / 4) ** 2))
        gains = np.exp(
            2560
            * (
                np.sqrt(
                    1 - (e * (n / (4 * s.U) + np.sqrt(1 - (n / 4) ** 2)) / 256) ** 2
                )
                - 1
            )
        )
        expected = f * gains
        phi = np.column_stack([expected * np.cos(g), (expected * np.sin(g))[:, 1:]])
        assert abs(phi - (M[:, 1:6] + 1j * M[:, 6:])).max() < 2 * s.EPS
        assert row["held"]["worst_fraction"] < 1
        assert row["motion"]["minimum_speed"] > 0
        if h in {"P", "Q"}:
            assert row["terminal_check"]["marked_velocity_checks"] == 216
            assert row["terminal_check"]["unmarked_velocity_checks"] == 10


def test_removing_the_transverse_datum_loses_a_coordinate():
    # Any third coordinate alters the ranges while the unconditioned
    # fixed-plane wave readings only use X and Z.
    raw = saved("rail_interference")
    q = raw["panels"]["Q"]
    data = saved("rail_space")["panels"]["Q"]
    X = np.array(data["sites"])
    altered = X.copy()
    altered[7, 1] = 0

    def project(x):
        return s.U * x[:, 0] + (1 - s.C) * x[:, 1] / 2 + s.C * x[:, 2]

    Y, _ = s.reconstruct(q, raw["unit"], project(altered), 0.0)
    np.testing.assert_allclose(Y, altered, atol=1e-8)
    assert abs(s.distances(Y) - s.distances(X)).max() > 0.4
