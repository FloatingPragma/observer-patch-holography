"""Check the common phase, the response matrix and the matching of deliveries."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen.spectra.identification import (
    scales, width,
)


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_bytes())


def test_pooled_bins_count_each_adjacent_sign_once():
    rng = np.random.default_rng(42)
    n = 8
    signs = rng.integers(-1, 2, size=(10*n+1, 40))
    for odd in (False, True):
        short, long = ("odd_pi", "odd_free") if odd else ("pi_width", "free_width")
        row = {short: width.panel(signs, n, 3, odd=odd), long: width.panel(signs, n, 5, odd=odd)}
        counts = scales.hand([row], odd=odd)
        selected = []
        for i in range(10*n):
            t = i/n
            if t < .5 or 2.5 <= t < 3.5 or 4.5 <= t < 6 or t >= 9.5:
                for j in range(int(odd), signs.shape[1], 2):
                    if signs[i, j] and signs[i+1, j]:
                        selected.append(signs[i+1, j])
        assert counts["n"] == len(selected)
        assert counts["plus"] == selected.count(1)


def test_ratio_encloses_the_response_eigenangles_and_separates_levels():
    doc = scales.summarize(read("width"), read("uniform"))
    stored = read("scales")
    for row, expected in zip(doc["levels"], stored["levels"], strict=True):
        assert row.keys() == expected.keys()
        assert row["runs"] == expected["runs"]
        for key in ("radians_per_write", "per_hand_radian", "extra_upper"):
            if key in row:
                np.testing.assert_allclose(row[key], expected[key], rtol=1e-11)
    low, middle, high = doc["levels"][2:]
    for row in doc["levels"][:2]:
        assert "radians_per_write" not in row
    for row in (low, middle, high):
        left, right = row["per_hand_radian"]
        angles = []
        for a in row["drift"][0]:
            for b in row["restoring"][0]:
                motion = np.array([[1-a*b, a], [-b, 1.]])
                omega = np.angle(np.linalg.eigvals(motion)).max()
                angles.extend(omega/t for t in row["phase"][0])
        np.testing.assert_allclose([left, right], [min(angles), max(angles)])
        # Read the registered control only after the estimate.
        reference = next(r["gain"] for r in read("uniform")["runs"] if r["run"] == row["runs"][0])
        for name, value in (("drift", reference/3), ("restoring", reference/3), ("phase", np.pi/6)):
            lower, upper = row[name][0]
            assert lower <= value <= upper
        grid = np.linspace(*row["drift"][0], 101)
        assert np.all(grid*(row["restoring"][0][1]-grid) <= row["extra_upper"]**2 + 1e-14)
    assert high["per_hand_radian"][1] < min(
        r["per_hand_radian"][0] for r in (low, middle))


def test_unmatched_and_incomplete_histories_fail_closed():
    motion = read("width")
    for key in ("run", "active", "manifest", "receivers", "writes"):
        other = read("uniform")
        other["runs"][0][key] = None
        with pytest.raises(ValueError):
            scales.summarize(motion, other)
    other = read("uniform")
    other["runs"][0]["rate_difference"].pop()
    with pytest.raises(ValueError, match="incomplete"):
        scales.summarize(motion, other)
    motion["runs"][-1]["free_width"]["left"]["plus"] += 1
    with pytest.raises(ValueError, match="wing"):
        scales.summarize(motion, read("uniform"))
