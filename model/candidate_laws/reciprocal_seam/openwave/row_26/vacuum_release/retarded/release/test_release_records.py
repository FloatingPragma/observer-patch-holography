"""Recover the comparisons from the stored observer means alone."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ANGLES = np.arange(6) * np.pi / 3
DIRECTION = np.column_stack((np.cos(ANGLES), np.sin(ANGLES)))
POSITIONS = (DIRECTION + np.roll(DIRECTION, -1, axis=0)) / 3
BANDS = json.loads((HERE / "readings.json").read_text())
RECOIL = json.loads((HERE / "recoil.json").read_text())


def coefficient(visibility):
    speed = np.sqrt(1.5) / 3
    covariance = np.sqrt(0.75) / (4 * np.pi * 18 * 1.5**1.5)
    return np.pi * (4 * 3 * covariance) ** 2 * visibility / (128 * speed)


def project(row, through):
    a = np.asarray(through)
    landing = (2 * a - np.roll(a, 1) - np.roll(a, -1)) / 12
    assert abs(landing.sum()) < 1e-17
    displacement = landing @ POSITIONS
    r = row["pos"] @ DIRECTION[:2]
    radius = np.linalg.norm(r)
    return landing, -displacement @ r / radius, radius


def test_both_ranges_and_schedules():
    assert [b["base"] for b in BANDS] == [16, 32]
    for b, tolerance in zip(BANDS, [0.018, 0.0044], strict=True):
        assert len(b["runs"]) == 2
        np.testing.assert_allclose(b["coefficient"], coefficient(b["F2"]), rtol=1e-12)
        for run in b["runs"]:
            assert len(run["rows"]) == 7
            for row in run["rows"]:
                landing, inward, radius = project(row, row["through"])
                np.testing.assert_allclose(landing, row["landing"], atol=1e-18)
                slope = inward / b["F1"]
                np.testing.assert_allclose(slope, row["inward_per_work"], rtol=1e-10)
                assert abs(row["transverse_per_work"]) < 0.00025 * slope
                assert abs(radius**2 * slope / coefficient(b["F2"]) - 1) < tolerance
        other = b["other_period_ratios"]
        for row, variant in zip(b["runs"][0]["rows"], other, strict=True):
            assert abs(row["ratio"] - variant) < 0.00061


def test_rest_release_is_inward_and_has_positive_mobility():
    assert [w["steps"] for w in RECOIL["runs"]] == [334, 392]
    for bank, pilot in zip(RECOIL["runs"], BANDS[-1]["runs"], strict=True):
        for row, alt in zip(bank["rows"], pilot["rows"], strict=True):
            assert row["pos"] == alt["pos"]
            zero, plus, minus, twice = np.array(row["work"]).T
            assert np.max(abs(plus - minus) / 4) < 1e-15
            x, left, right = (twice - zero) / 8
            y = (2 * (left + right) - x) / 3
            xy = (left - right) / np.sqrt(3)
            matrix = [[x, xy], [xy, y]]
            np.testing.assert_allclose(matrix, row["mobility"], atol=1e-15)
            assert np.linalg.eigvalsh(matrix).min() > 0.1629
            _, inward, radius = project(row, row["response"])
            np.testing.assert_allclose(row["inward"], inward, rtol=1e-10)
            ratio = radius**2 * inward / coefficient(RECOIL["probe_double"])
            assert abs(ratio - 1) < 0.0044
            assert abs(ratio - alt["ratio"]) < 1e-6
        near, far = (bank["rows"][j] for j in (0, 4))
        assert near["pos"] == [32, 0] and far["pos"] == [64, 0]
        assert 0.250 < far["inward"] / near["inward"] < 0.251
