"""Recover the release comparisons and check the underlying charge orders."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.probes import compare as c

HERE = Path(__file__).parent
DATA = json.loads((HERE / "readings.json").read_text())
LOW, COLOUR, ROTATED = (DATA["cases"][k] for k in ("lower", "colour", "rotated"))


def test_signed_orders_and_compensation():
    # Check all four cross phases against the older two-order decomposition.
    E, _ = c.mesh.grid(128)
    _, low = c.electrostatic(E, -3)
    _, col = c.electrostatic(E, 1)
    _, rot = c.electrostatic(E, 1, 1)
    for sites in (c.V[::2] + 9 * c.U[::2]):
        assert np.linalg.norm((sites - c.V) @ c.mesh.B / 3, axis=1).min() > 2 / np.sqrt(3)
    for hop in (1, 2):
        def pair(x):
            return np.roll(x, 1, axis=-1), np.roll(x, 1 - hop, axis=-1)

        a, b = pair(low)
        # Swapping the moving charge reverses and divides the probe difference.
        for x in (col, rot):
            f, g = pair(x)
            np.testing.assert_allclose(a - b, -3 * (f - g), atol=1e-15, rtol=0)
        for i, side in enumerate((-1, 1)):
            u, v, j, vq, jq = c.mesh.detunings(
                E, c.PLACES, side, single=hop == 1, full=True
            ).transpose(3, 1, 0, 2)
            expected = np.stack([v + j, v - j, vq + jq, vq - jq], axis=2)
            np.testing.assert_allclose((a[i] - b[i]) / 2, expected, atol=1e-15, rtol=0)
            both = a[i] + b[i]
            np.testing.assert_allclose((both[:, :, 0] - both[:, :, 1]) / 4, u, atol=1e-15)
    assert np.max(abs(col - rot)) > 1e-6


def test_stopped_motion_and_relative_strength():
    old = json.loads((HERE.parent / "release/readings.json").read_text())[0]["runs"][0]
    assert old["steps"] == DATA["steps"]
    baseline = {tuple(r["pos"]): r["ratio"] for r in old["rows"]}
    for case in (LOW, COLOUR, ROTATED):
        F = np.exp(-case["charge"] ** 2 * DATA["unit_norm2"] / 2)
        for row in case["rows"]:
            zero, plus, minus, twice = np.array(row["work"]).T
            assert abs(plus - minus).max() / 4 < 1e-15
            assert abs((twice - zero) / 8 - F / 6).max() < 8e-6
            # Recover the vector from the six landing changes, with all starts.
            x = np.array(row["through"])
            land = (2 * x - np.roll(x, 1) - np.roll(x, -1)) / 12
            r = row["pos"] @ c.mesh.B
            inward = -(land @ c.RIM) @ r / np.linalg.norm(r)
            assert abs(inward - row["inward"]) < 1e-18 and inward > 0
            assert abs(inward * (r @ r) / case["coefficient"] - 1) < 0.018
            if case is LOW:
                assert abs(row["scaled"] - baseline[tuple(row["pos"])]) < 1.2e-6
    for tag in (COLOUR, ROTATED):
        for a, b in zip(LOW["rows"], tag["rows"], strict=True):
            assert a["pos"] == b["pos"] and 8.42 < a["inward"] / b["inward"] < 8.48
    L = DATA["unit_norm2"]
    assert abs(LOW["coefficient"] / COLOUR["coefficient"] - 9 * np.exp(-12 * L)) < 1e-12
    assert abs(LOW["mobility"] / COLOUR["mobility"] - np.exp(-4 * L)) < 1e-12


def test_same_recoil_opposite_acceleration():
    a = DATA["controls"]["uniform_or_staggered"]
    b = DATA["controls"]["rotated_blocks"]
    np.testing.assert_array_equal(a["work"], b["work"])
    for case in (a, b):
        zero, plus, minus, twice = np.array(case["work"]).T
        assert abs(plus - minus).max() < 1e-15
        assert min((twice - zero) / 8) > 0.054
    acc = np.array(a["acceleration"])
    np.testing.assert_allclose(acc, -3 * np.array(b["acceleration"]), atol=1e-18, rtol=0)
    assert np.all((acc * (c.PLACES @ c.mesh.B)).sum(axis=1) < 0)
