"""Independent checks on the detector, angular forecast and inversion."""

from itertools import combinations
import json
from math import cos, pi, sin

import numpy as np
import pytest

from . import read as r


def test_archive_and_inference():
    data = r.record()
    assert data == json.loads((r.HERE / "record.json").read_bytes())
    assert data["separation"] > 0.205 and data["smallest_peak"] > 0.074
    for panel, pair, amount in [("Near", [1, 3], 1 / 27), ("Far", [3, 10], 1 / 243)]:
        entry = data["stations"][panel]
        assert entry["plus_minus"] == pair and abs(entry["amplitude"] - amount) < 1e-12
        assert entry["weak_residual"] > 0.25
        for arm in entry["controls"].values():
            assert arm == [0.0] * 12
        raw = np.array(entry["neutral_by_phase"]) - entry["blank_by_phase"]
        out = r.contrast(raw)
        np.testing.assert_allclose(out, entry["signed"], atol=4e-14, rtol=0)
        assert abs(out.sum()) < 1e-13
        assert max(abs(out[r.BINS])) > 3.6e-6
        np.testing.assert_allclose(
            out[r.CHECK], entry["predict_unused"], atol=4e-14, rtol=0
        )


def test_charge_and_phase():
    for f in [0.0, 1 / 27, -1 / 243, 3.5]:
        delta = (1 - 2 * f) / 108
        expected = [(1 - cos(i * pi / 2 - delta)) / 2 for i in range(4)]
        np.testing.assert_allclose(r.trigger(f), expected, atol=1e-14, rtol=0)
        np.testing.assert_allclose(r.trigger(f, copy=True), 0.5, atol=1e-14, rtol=0)
        y = r.contrast(r.trigger(f))
        assert abs(y - sin(f / 54)) < 1e-14
    enrolled = dict(
        json.loads((r.LAW / "openwave/row_28/light_area/ports.json").read_bytes())
    )
    stations = json.loads(r.SOURCE.read_bytes())["rows"]
    for sequence, station in zip(
        r.record()["stations"].values(), stations, strict=True
    ):
        for line, gate in zip(sequence["probe_balance"], station["links"], strict=True):
            assert line[0] == station["receiver"] and gate["peer"] not in line
            divergence = dict.fromkeys(line, 0)
            for flow, a, b in zip((1, 2, 3), line[:-1], line[1:], strict=True):
                assert b in [x for x, _, s in enrolled[a] if s != 3]
                divergence[a] += flow
                divergence[b] -= flow
            assert list(divergence.values()) == [
                r.ports.ball.CHARGE_THIRDS[i] for i in (1, 1, 1, 5)
            ]


def test_forecast_and_reversal():
    data = json.loads((r.ports.HERE / "record.json").read_bytes())
    d = r.angular(data)
    slow = d / 4
    np.testing.assert_allclose(slow @ slow, slow, atol=1e-12, rtol=0)
    for t in [0, pi / 2, r.EXPOSURE, 4.1]:
        np.testing.assert_allclose(r.material(t), r.forecast(d, t), atol=2e-13, rtol=0)
    for a, b in r.PAIRS:
        z = sin(1 / 1458) / 3
        y = z * (r.material()[:, a] - r.material()[:, b])
        pair, err, rest, f = r.decode(y[r.BINS], r.forecast(d))
        assert pair == (a, b) and err < 1e-10 and abs(f - 1 / 27) < 1e-12
        np.testing.assert_allclose(rest, y, atol=1e-13, rtol=0)
    with pytest.raises(ValueError):
        r.decode(np.zeros(5), r.forecast(d))


def test_four_bins_lose_an_ordered_pair():
    # Codes use only which of the four dot products occurs, for all exposures.
    dots = r.angular(json.loads((r.ports.HERE / "record.json").read_bytes()))
    bins = np.unique(dots, return_inverse=True)[1].reshape(12, 12)
    binary = np.eye(4, dtype=int)[bins]
    patterns = np.stack([binary[:, a] - binary[:, b] for a, b in r.PAIRS])
    for axes in combinations(range(12), 4):
        keys = {sample.tobytes() for sample in patterns[:, axes, :]}
        assert len(keys) < 132
    assert len({x.tobytes() for x in patterns[:, r.BINS, :]}) == 132
