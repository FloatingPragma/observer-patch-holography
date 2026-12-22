"""Meter timing, numerical perturbation scope and archived precision tests."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import drive, precision
from ...chime import sphere
from ...unison.candidate import appointments


def test_shift_preserves_sign_and_history():
    x = np.array([-1.25, 3.0, 5.0])
    for edge in (0, 1):
        for method in precision.METHODS:
            y = precision.shift(x, edge, method)
            assert not np.shares_memory(x, y)
            assert np.array_equal(np.sign(y), np.sign(x))
            assert list(np.flatnonzero(x != y)) == (
                [edge] if method in ("spacing", "small") else []
            )
            if method == "spacing":
                assert np.nextafter(y[edge], 0.0) == x[edge]
            if method == "small":
                assert abs(y[edge] - x[edge]) == pytest.approx(1e-12, rel=0.001, abs=0)


def test_one_update_and_final_reading():
    # Synthetic decoder controls. No simulated observations are used.
    faces = sphere.sphere(0).tolist()
    geometry = dict(
        level=0, faces=faces, neighbors=sphere.adjacency(faces), ballots=list(range(20))
    )
    geometry["partners"] = appointments(geometry)[0]
    contrast = np.linspace(-1, 1, 30)
    gain = np.zeros((3, 30), int)
    results = []
    for method in ("native", "independent"):
        _, (y, x) = precision.predict((geometry, contrast, gain, 4), method)
        other = gain.copy()
        other[2, 4] = 1
        _, (y1, x1) = precision.predict((geometry, contrast, other, 4), method)
        assert y.shape == (4, 30) and x.shape == (4, 12, 4)
        assert not y[0].any()
        np.testing.assert_array_equal(y1[:-1], y[:-1])
        np.testing.assert_array_equal(x1[:-1], x[:-1])
        np.testing.assert_allclose(y1[-1] - y[-1], other[-1], atol=1e-13)
        assert np.linalg.norm(x1[-1] - x[-1]) > 0.1
        results.append((y1, x1))
    for a, b in zip(*results, strict=True):
        np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def test_prefix_and_projection():
    a = np.zeros((4, 3))
    b = a + 0.08
    g = precision.gap(a, b)
    assert g["single"] == [None, None, None]
    assert g["prefix"] == [2, None, None]
    assert precision.first(np.array([0.1, 1, 10, 11])) == [2, 3, 4]
    forecasts = dict(native=a, independent=b, spacing=a)
    row = precision.window(a, forecasts)
    assert row["comparisons"]["spacing"]["other"] is None
    assert row["comparisons"]["independent"]["native"] == 0
    assert row["comparisons"]["independent"]["other"] == pytest.approx(0.16)
    assert row["fits"]["independent"]["power"] == pytest.approx(0.16**2)


def test_archive_crossings_and_score_identities():
    record = json.loads((precision.HERE / "precision.json").read_bytes())
    assert (
        record["plan"]
        == precision.PLAN
        == sha256((precision.HERE / "PRECISION_PLAN.md").read_bytes()).hexdigest()
    )
    assert record["manifest"] == drive.SURVEY
    assert record["inputs"]["edge"] == 964
    assert record["alpha"] == precision.ALPHA
    assert record["critical"] == pytest.approx(precision.Z)
    for inst in ("electric", "loop"):
        data = record[inst]
        assert len(data["windows"]) == 15
        for row in data["windows"]:
            assert row["fits"]["native"]["tail"] > precision.ALPHA
            for trial in row["comparisons"].values():
                assert abs(trial["native"]) < precision.Z
                assert (abs(trial["other"]) > precision.Z) == (row["labels"][0] >= 129)
        for mode, g in data["gaps"].items():
            x = np.asarray(g["labels"])
            assert len(x) == 750
            assert g["single"] == precision.first(x)
            assert g["prefix"] == precision.first(np.sqrt(np.cumsum(x**2)))
            for row in data["windows"]:
                a, b = row["labels"]
                hit = row["comparisons"][mode]
                assert hit["distance"] == pytest.approx(np.linalg.norm(x[a - 1 : b]))
                assert hit["rms"] == pytest.approx(
                    hit["distance"] / np.sqrt(row["count"])
                )
                if hit["distance"]:
                    assert hit["other"] - hit["native"] == pytest.approx(
                        hit["distance"], abs=1e-12
                    )
                else:
                    assert hit["other"] is hit["native"] is None


def test_same_late_readings_as_departure_comparison():
    precision_run = json.loads((precision.HERE / "precision.json").read_bytes())
    departure = json.loads((precision.HERE / "beacon.json").read_bytes())
    assert departure["inputs"] == precision_run["inputs"]
    for instrument in ("electric", "loop"):
        # Each scalar appears once after excluding the overlapping home group.
        groups = [
            row
            for row in departure["rows"]
            if row["instrument"] == instrument and row["ring"] != "home"
        ]
        last = precision_run[instrument]["windows"][-1]
        assert last["labels"] == [563, 750]
        assert last["count"] == sum(r["count"] for r in groups)
        for method in ("native", "independent"):
            power = sum(r[method]["power"] for r in groups)
            assert last["fits"][method]["power"] == pytest.approx(power, rel=1e-12)
        gap = last["comparisons"]["independent"]["distance"]
        assert gap**2 == pytest.approx(
            sum(r["gap"]["recorded"] ** 2 for r in groups), rel=1e-12
        )
