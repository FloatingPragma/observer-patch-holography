"""Controls for the contrast of sums over actual hand paths."""

import json
import numpy as np
import pytest
from . import phase, read, settle, work


def test_checked_contrasts():
    result = work.report()
    old = json.loads((settle.HERE / "work.json").read_bytes())
    assert result.keys() == old.keys()
    assert result["view"] == old["view"] and result["plan"] == old["plan"]
    for level, data in result["panels"].items():
        assert data["rank"] == data["n"]
        for key in ("observed", "expected", "lower", "retained", "unit_cost"):
            for block in ([], ["independent"], ["offset"]):
                d = data
                e = old["panels"][level]
                for name in block:
                    d, e = d[name], e[name]
                assert d[key] == pytest.approx(e[key], abs=1e-8)
        assert data["individual"]["expected_snr"] < 5
        assert 0 < data["lower"] < data["unit_cost"]
    for name, data in result["data"].items():
        for a, b in zip(data["readings"], old["data"][name]["readings"], strict=True):
            assert a == pytest.approx(b, abs=1e-8)


def test_kinetic_derivative_and_transverse_null():
    info, tape, _ = settle.read("L2-1562001", phase.ROOT, True)
    rows = read.select(info, tape["lab"])
    k, x = work.kernels(info, tape, rows)
    y = (tape["lo"][1:] + tape["hi"][1:]).ravel() / 2

    def cost(field):
        return (field @ field) / 12

    forward = np.array([cost(x + v) - cost(x - v) for v in k.T]) / 2
    backward = np.array([cost(-x + v) - cost(-x - v) for v in k.T]) / 2
    np.testing.assert_allclose(forward, -backward, atol=1e-10)
    np.testing.assert_allclose((5 / 3) * forward, work.C * (x @ k), atol=1e-10)
    assert np.linalg.norm(forward) > 0
    v = k @ np.linalg.lstsq(k, x, rcond=None)[0]
    residual = x - v
    assert cost(residual) > cost(v) > 0
    np.testing.assert_allclose(k.T @ residual, 0, atol=1e-9)
    np.testing.assert_allclose(k.T @ (y + residual), k.T @ y, atol=1e-9)
    np.testing.assert_allclose(
        (work.C**2) * 3 * (k.T @ k), (work.C * k).T @ (3 * work.C * k), atol=1e-9
    )
    assert np.linalg.norm(k.T @ k - np.diag(np.sum(k * k, axis=0))) > 1


def test_meter_controls():
    info, tape, _ = settle.read("L2-1562003", phase.ROOT, True)
    rows = read.select(info, tape["lab"])
    k, x = work.kernels(info, tape, rows)
    y = (tape["lo"][1:] + tape["hi"][1:]).ravel() / 2
    v = k @ np.linalg.lstsq(k, x, rcond=None)[0]
    steps = info["passes"] - 1
    profile = x.reshape(steps, -1)
    static = np.broadcast_to(profile.mean(0), profile.shape).ravel()
    z = x - static
    # A displacement along the old gain affects the ordinary path statistic.
    assert abs(v @ z) > 1
    for shift in (0.0, 1.0, -2.0):
        orth = work.independent(k, x, y + shift * z, v, steps)
        assert orth == pytest.approx(work.independent(k, x, y, v, steps), abs=1e-8)
        diff = work.offset_control(k, x, y + shift * static, steps)
        assert diff == pytest.approx(work.offset_control(k, x, y, steps), abs=1e-8)
