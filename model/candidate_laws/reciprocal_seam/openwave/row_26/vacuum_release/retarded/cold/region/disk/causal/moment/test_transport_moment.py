"""Controls for local, nonradial and temporal comparisons."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.moment import (
    transport as t,
)


def test_exact_integer_virial():
    # No floats: arbitrary signed calibration on the 61 central sites.
    n = 40
    x, y = t.coords(n)
    r = t.radius(n)
    rng = np.random.default_rng(22583)
    for _ in range(20):
        z = rng.integers(-6, 7, size=(n, n)) * (r <= 16)
        H = t.lap(z)
        # [X,H]z for X=r².
        commutator = r * H - t.lap(r * z)
        # Signed local gradient with Fourier multiplier i grad λ.
        u, v, w = [t.adjacent(z, d) - np.roll(z, d, (0, 1)) for d in t.AXES]
        a, b = u + w, v - w
        assert np.sum(H * commutator) == np.sum(a * a + a * b + b * b)
        # The first moment of the same motion is conserved.
        for coord in (x, y):
            assert np.sum(H * (coord * H - t.lap(coord * z))) == 0


def test_nonradial_motion_and_translation():
    rng = np.random.default_rng(174)
    z = rng.normal(size=(64, 64)) * (t.radius(64) <= 16)
    q = t.run_path(z, 9)
    shifted = t.run_path(np.roll(z, (4, 2), (0, 1)), 9)
    assert abs(shifted["initial"] - q["initial"]) > 1
    for a, b in zip(q["records"], shifted["records"], strict=True):
        np.testing.assert_allclose(
            a["corrected_change"], b["corrected_change"], atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(
            a["corrected_change"], q["rate"] * a["age"] ** 2, atol=1e-11, rtol=0
        )


def test_spatial_refinement():
    n = 96
    gap = []
    for s in (3, 6, 12, 24):
        z = np.maximum(0, 1 - t.radius(n) / s**2) ** 3.5
        result = t.run_path(z, 2)
        g = result["fractional_loss"]
        gap.append(g)
        assert 0.097 * result["roughness"] < g < 0.130 * result["roughness"]
    assert np.all(np.diff(gap) < 0)
    assert gap[-1] < 0.005


def test_same_age_ledger_and_control():
    records = json.loads((t.HERE / "readings.json").read_text())
    t.verify(t.run(), records)
    one, smooth = [records[1]["profiles"][k] for k in ("one", "smooth")]
    for arm in (one, smooth):
        initial = arm["records"][1]
        assert initial["centred_change"] < 0 < initial["seam_only_bounds"][0]
        for row in arm["records"][1:]:
            left, right = row["seam_only_bounds"]
            assert left <= row["corrected_change"] <= right
            assert row["largest_visibility_slope"] > 0
            assert all(x < 0 for x in row["eta_volume_required"])
            v = row["estimated_from_disks"]
            np.testing.assert_allclose(
                np.array(v) * (-np.pi / (2 * t.C)), row["eta_volume_required"]
            )
            assert v[1] != v[0]
    assert one["records"][1]["fraction_of_current"][0] > 1.3
    for row in smooth["records"][1:]:
        assert (
            min(row["fraction_of_current"]) > 1.03
            and max(row["fraction_of_current"]) < 1.04
        )
        assert row["centred_change"] < 0 < row["corrected_change"]


def test_hand_and_incoming_ray():
    # A free optical perturbation on a copy follows its own measured
    # recurrence, even directly through the interior of the signal.
    n = 32
    z = np.sqrt(18) * np.maximum(1 - t.radius(n) / 25, 0) ** 3.5
    seed = np.zeros_like(z)
    seed[0, 0] = 1
    B = z * 0
    pair = [t.signals(z + sign * seed, B) for sign in (1, -1)]
    pilot = t.signals(seed, B)
    for i in [0, 1]:
        np.testing.assert_allclose(
            (pair[0][i] - pair[1][i]) / 2, pilot[i], atol=1e-14, rtol=0
        )
    # One-slot displacement phase at the centre. Mixture hides its sign.
    theta = t.signals(z, B)[1][0, 0] / 18
    blank = np.exp(-1j / 18)
    for p in (0.01, 0.5, 1.0):
        measured = (
            blank * (1 - p) + p * blank * (np.exp(1j * theta) + np.exp(-1j * theta)) / 2
        )
        np.testing.assert_allclose(np.angle(measured), np.angle(blank), atol=1e-14)
        assert abs(measured) < abs(blank)
