"""Invert only the binned exterior records. Check the withheld settings."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "readings.json").read_text())
LOCAL = json.loads((HERE.parent / "readings.json").read_text())
assert DATA["run"] == LOCAL["run"]


def inverse():
    # Use double-angle identities for the ratio, independent of the arm sum.
    cal = DATA["calibration"]
    n = np.array(DATA["turns"])
    u = -np.outer(cal["pilot"], n) / 36
    v = np.outer(cal["covariance"], n)
    visibility = np.exp(-np.outer(cal["variance"], n * n) / 2)
    unit = visibility * np.sin(u) * np.sinh(v) / 10
    ratio = 16 * np.cos(u) * np.cos(2 * u) * np.cosh(v) * np.cosh(2 * v)
    np.testing.assert_allclose(abs(u[:, 0]), 4 / 972, atol=1e-15, rtol=0)
    assert np.all(np.diff(ratio) > 0.008) and ratio.min() > 16.002
    return np.stack([unit, unit * ratio], axis=-1)


def difference(row):
    return (np.asarray(row["signal"]) - row["dephased"]) / DATA["scale"]


def test_only_two_tours_predict_third_and_parities():
    A = inverse()
    K = np.linalg.inv(A[:, :2])
    assert abs(K).sum(2).max() < DATA["calibration"]["inverse_bound"] < 2.301e9
    assert abs(K.sum(1)).sum(1).max() < 2.157e9
    held = A[:, 2:3] @ K
    assert abs(held).sum(2).max() < 0.464
    for name, row in DATA["rows"].items():
        readings = difference(row)
        x = (K @ readings[:, :2, None])[:, :, 0]
        np.testing.assert_allclose(
            (held @ readings[:, :2, None]).ravel(), readings[:, 2], atol=1.6e-14, rtol=0
        )
        E = 52 - x.sum() / 2
        assert abs(E - row["energy"]) < 1e-8
        assert abs(E - row["local"]) < 6e-5
        if name.startswith("port"):
            where = int(name[4])
            which = int(name[-1])
            assert np.max(abs(np.delete(x, where, axis=0))) < 2.4e-5
            assert x[where, int(which == 4)] > 0.96
            assert abs(x[where, int(which != 4)]) < 2.4e-5
        else:
            bank = np.asarray(LOCAL["rows"][name]["joint"])
            assert abs(E - 50 - bank[:, 3:].sum()) < 6e-5
            np.testing.assert_allclose(
                x.sum(0), LOCAL["rows"][name]["sum_currents"], rtol=0, atol=1.2e-4
            )


def test_response_is_not_an_area_calibration():
    rows = DATA["rows"]
    for key in ("ordinary", "imaginary", "one_word"):
        assert not difference(rows[key]).any()
    fixed, changed = rows["same_work"], rows["same_weak_light"]
    assert abs(fixed["local"] - 52) < 1e-10 and changed["local"] > 52.008
    for row in (fixed, changed):
        p = np.array(row["dephased"]) / DATA["scale"]
        assert np.min(p) > 0.5
        assert np.all(np.log((1 - p) / p) * difference(row) < 0)
    assert np.min(difference(fixed)[:, 0]) > 5.59e-8
    np.testing.assert_allclose(difference(changed)[:, 1], 3.5e-12, atol=2e-14, rtol=0)
