"""Check signed responses, gain control, numerical tolerances and tape replay."""

import json

import numpy as np
import pytest

from . import guide_current as gc
from . import guide_spectrum as gs


@pytest.fixture(scope="module")
def measured():
    data = gc.tapes(gc.HORIZON)
    source = json.loads(gc.OUT.read_bytes())
    np.testing.assert_allclose(
        data[source["sampled_sweeps"]], source["sign_plus_X_Y"], atol=2e-13, rtol=0
    )
    return gc.ordered(data)


def test_replay_and_signed_difference(measured):
    saved = json.loads(gs.OUT.read_bytes())
    report = gs.report(measured)
    for name in gs.WINDOWS:
        row = report["observed"][name]
        raw = np.array(row.pop("readings"))
        np.testing.assert_allclose(
            raw, saved["observed"][name].pop("readings"), atol=2e-9, rtol=0
        )
        indices, t, h = gs.window(name)
        assert np.all(np.diff(indices) == 1) and sum(h) < 259
        # Only the imaginary first lag contributes to this contrast.
        prediction = [
            2 * np.pi * np.sum(h[1:] * h[:-1] * np.sin(s * np.diff(t)))
            for s in gs.FREQUENCIES[::2]
        ]
        np.testing.assert_allclose(raw[::2] - raw[1::2], prediction, atol=3e-9, rtol=0)
        flipped = gs.response(measured.conj(), t, h)
        np.testing.assert_allclose(flipped[1::2], raw[::2], atol=2e-9, rtol=0)
    assert report == saved
    with pytest.raises(ValueError):
        gs.response(measured[:10], t, h)


def test_detector_and_controls(measured):
    target = gs.continuum()
    channels = {}
    for name in gs.WINDOWS:
        _, t, h = gs.window(name)
        channels[name] = gs.response(measured, t, h)
    for name in ("log_first", "log_second", "linear"):
        np.testing.assert_allclose(
            channels[name],
            target["linear" if name == "linear" else "log"],
            rtol=0,
            atol=0.01,
        )
    assert np.min(channels["log_second"] - channels["linear"]) > 0.1
    np.testing.assert_allclose(
        channels["log_first"] / channels["log_second"], 1, atol=0.007, rtol=0
    )
    np.testing.assert_allclose(
        channels["fixed_first"] / channels["fixed_second"], 4, atol=0.05, rtol=0
    )
    for s in (1, 3, 5):
        # One unknown common gain on both frequency signs cancels.
        def ratio(name):
            return channels[name][s] / channels[name][s - 1]

        lower = (target["log"][s] - 0.01) / (target["log"][s - 1] + 0.01)
        upper = (target["linear"][s] + 0.01) / (target["linear"][s - 1] - 0.01)
        assert ratio("log_second") > lower > upper > ratio("linear")
    eps = 1e-9
    assert np.pi * 259**2 * (10 * eps + 23 * eps**2) < 0.00211


def test_quadrature_and_continuum_odd_part():
    fine = gs.continuum(16)
    for name, v in gs.continuum().items():
        np.testing.assert_allclose(v, fine[name], atol=1e-10, rtol=0)
        # ||cos²(πt/4)||² on [-2,2] is 3/2.
        np.testing.assert_allclose(
            v[::2] - v[1::2], 3 * np.pi * gs.FREQUENCIES[::2], atol=1e-7, rtol=0
        )
    assert 2 * 128 * 2100 * (1 / 4) ** 24 / (1 - 1 / 4) + 8 / 128**4 < 4e-8
