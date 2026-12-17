"""Independent guide calibration, directed charge transfer and boundary controls."""

import json
from math import cos, sin, sqrt

import numpy as np
import pytest

from . import packet as pc
from . import wave


@pytest.fixture(scope="module")
def data():
    return pc.report()


def test_receipts(data):
    old = json.loads(pc.OUT.read_text())
    for field in ("homes", "manifest_sha256", "grid"):
        assert old[field] == data[field]
    for field in ("packets", "local"):
        for a, b in zip(old[field], data[field], strict=True):
            for name in a:
                np.testing.assert_allclose(a[name], b[name], rtol=0, atol=1e-12)


def velocity(guide, k):
    """Only the sharp and three-ray readings, independently of the prepared packet."""
    p = 1 - sqrt(guide.sharp()[0])
    rows = guide.terminal(k)
    measured = np.angle(wave.signed(rows) / wave.signed(guide.terminal(0)))
    w = wave.frequency(rows)
    assert abs(k - measured) < 1e-12
    assert abs(wave.signed(rows)) > 0.999
    if abs(k) > 0.5:
        assert 0.35 < w < 1.51
    else:
        assert 0.066 < w < 0.25
    assert np.linalg.svd(wave.frames(rows)[1], compute_uv=False)[-1] > 0.999
    return p * sin(measured) / sin(w)


def test_both_transfers_and_local_current(data):
    reg = wave.registration()
    guides = {f: wave.Guide(reg, f) for f in (-1, 0)}
    speeds = [velocity(guides[-1], k) for k in pc.GRID]
    for arm in data["packets"]:
        forecast = np.dot(arm["weights"], speeds)
        assert 0.35 < arm["direction"] * forecast < 0.351
        raw = np.array(arm["rates"])
        np.testing.assert_allclose(raw.sum(axis=1), 1, rtol=0, atol=1e-13)
        assert raw[:2, [0, 11]].max() < 1e-25
        assert np.max(abs(pc.shifts(raw)[:2] - forecast)) < 1e-12
        assert abs(pc.shifts(raw)[2] - forecast) > 0.003
        np.testing.assert_allclose(raw[0], arm["copied"][0], rtol=0, atol=1e-13)
        assert min(abs(pc.shifts(arm["copied"])[:2] - forecast)) > 0.075
    left, right = [np.array(a["rates"])[1].reshape(6, 2) for a in data["packets"]]
    np.testing.assert_allclose(right.sum(axis=1), left.sum(axis=1), atol=1e-12, rtol=0)
    assert abs(right - left).max() > 0.15
    for arm in data["local"]:
        diff = 6 * np.diff(arm["rates"])[::2]
        np.testing.assert_allclose(
            diff, velocity(guides[arm["field"]], arm["pitch"]), atol=1e-12, rtol=0
        )


def test_two_empty_turns_and_error():
    reg = wave.registration()
    g, chi = pc.guide_action.prices(reg)
    modes, freq, _ = pc.basis(g, chi)
    np.testing.assert_allclose(modes.conj().T @ modes, np.eye(6), atol=1e-13, rtol=0)
    assert np.linalg.svd(pc.stop_rows(modes, freq, 2), compute_uv=False)[-1] > 0.12
    assert np.linalg.svd(pc.stop_rows(modes, freq, 3), compute_uv=False)[-1] > 0.018
    for lower, upper in ((0.35, 1.51), (0.066, 0.25)):
        e = 1e-9
        dw = 102 * e / (0.999 - 51 * e) / sqrt(8) / cos(upper + 1e-5)
        s = sin(lower - dw)
        assert dw < 1e-5
        assert e / s + (0.5 + e) * (40 * e / s + dw / s**2) + 60 * e < 6e-6
