"""Calibration checks on the same ports, stocks and stopped copies."""

import json
import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway import (
    native as n,
    read as r,
)  # noqa: E402

pytestmark = pytest.mark.collider
g = r.gate


def test_stock_return():
    for face in [(0, 0), (1, 0), (-1, 4), (64, 0), (0, 64)]:
        for choice in range(3):
            for park in range(2):
                lengths = [n.exercise(face, choice, park, c) for c in (1, 2, 3)]
                assert len(set(lengths)) == 1


def test_relative_phase_after_both_resets():
    for link in (0.0, -2.5, 0.12):
        for angle in (0.0, 0.003, -0.45, 1.56, 4.0):
            for hand in (g.H, -0.55, 0):
                columns = n.columns(angle, link, hand)
                common = np.exp(-1j * (np.pi / 2 + hand) / 2)
                for column, sign in zip(columns, (1, -1), strict=True):
                    ref = g.exits(angle, sign, hand)[0]
                    np.testing.assert_allclose(column, common * ref, atol=3e-14, rtol=0)


def test_stopped_record():
    _, _, basis = n.optics()
    for v in (0.0, 0.012, 1.0):
        z = g.observe(v, r.V)[0]
        for t in (1, 80, 320):
            slots = 5805791
            idle = np.exp(1j * t * g.H)
            a = t / (3 * slots)
            m = idle * (1 - a) + a * z * np.exp(1j * (t - 1) * g.H)
            clock, banks = n.m.tomography(
                np.array([[1, m], [m.conjugate(), 1]]) / 2, basis
            )
            np.testing.assert_allclose(np.sum(banks, axis=1), 1, atol=2e-14)
            np.testing.assert_allclose(
                g.record(v, r.V, t, slots),
                [(1 + clock.real) / 2, (1 + clock.imag) / 2],
                atol=2e-14,
                rtol=0,
            )


def test_unchanged_light_without_sign_echo():
    # Both colours take the blue path. The local hand still advances during idle.
    for a in (0, 0.8, -0.3):
        blue, db = g.exits(a, 1)
        red, dr = g.exits(a, -1)
        unmarked = blue * np.exp(-1j * g.H)
        np.testing.assert_allclose(
            np.vdot(unmarked, blue), np.exp(1j * g.H), atol=2e-15
        )
        np.testing.assert_allclose(np.vdot(blue, db), np.vdot(red, dr), atol=2e-15)


def test_duty_and_preparation():
    x = json.loads((r.HERE / "readings.json").read_text())
    far = x["optical"][-1]
    f = far["timing"][1]
    assert f["width"] == 48 and f["endpoint"] > 0 > 3 * f["endpoint"] - 2 * f["paired"]
    assert far["clock_end_to_mid"] > 0
    for run in x["optical"]:
        for row in run["timing"]:
            assert row["bearing"] < 0 < row["endpoint"]
    assert all(0.97 < row["relative_to_kick"] < 1.007 for row in x["marker"])
    assert x["sensitivity"][1]["relative_to_kick"] > 3
    q = r.coefficients()
    np.testing.assert_allclose(q["ratio"], np.sinc(g.H / np.pi) / 2)
    np.testing.assert_allclose(3 * q["clock"], r.coefficients(choices=1)["clock"])
