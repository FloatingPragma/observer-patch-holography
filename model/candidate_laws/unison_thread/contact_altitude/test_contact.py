"""Verify the joined records, two timing controls and the aperture bound."""

import json
from pathlib import Path
import numpy as np
import pytest
from . import read


def test_replay():
    result = read.report()
    saved = json.loads(Path(__file__).with_name("receipt.json").read_bytes())
    for key in (
        "ordinary",
        "calibration",
        "manifest",
        "vertices",
        "edges",
        "receivers",
        "past_schedules",
    ):
        assert result[key] == saved[key]
    for t in ("54", "55"):
        step = result["steps"][t]
        assert step["words"] == saved["steps"][t]["words"]
        assert step["peers"] == saved["steps"][t]["peers"]
        np.testing.assert_allclose([step["b"], *step["d"]], 1 / 3, atol=1e-9, rtol=0)
        assert step["upper_q"] < read.Q
    for key in (
        "altitudes",
        "fixed_threshold",
        "min_s_ratio",
        "min_weight_factor",
        "earlier_log10_ratio_52",
    ):
        np.testing.assert_allclose(result[key], saved[key], rtol=1e-11)
    assert result["fixed_threshold"] > 219.97 > result["open_threshold"]
    assert result["min_weight_factor"] > 745753
    example = result["control"]
    assert max(*example["local_q_used"], example["all_q_cap"]) < example["q"]


def test_bad_mirror():
    info, _, lab, words = read.receive()
    words[-1, 397, 0] ^= 1
    with pytest.raises(AssertionError):
        read.orders(info, lab, words)


def test_aperture_and_angular_costs():
    # Check the analytical inequality on a grid. No detector data generated.
    info, *_ = read.receive()
    triangles = np.array(info["faces"])
    xyz = read.geometry.chart(triangles).xyz[triangles[397]]
    phases = np.linspace(0, 1, 13)
    f = phases[:, None, None]
    points = (1 - f) * xyz + f * np.roll(xyz, 1, axis=0)
    points /= np.linalg.norm(points, axis=2)[:, :, None]
    i = np.array(np.meshgrid(phases, phases, phases)).reshape(3, -1).T
    y = points[np.rint(i * 12).astype(int), np.arange(3)]
    chords = np.linalg.norm(y - np.roll(y, 1, axis=1), axis=2)
    assert np.min(chords + np.roll(chords, 1, axis=1)) >= read.H
    for u in (5, 76.729, 219.97, 256):
        cost = 2 * np.arcsinh(chords * u / 2)
        assert np.min(cost.sum(1)) >= read.costs(u)[1]
    assert read.costs(186, read.H - 4 * 0.01)[1] / 186 > read.Q
