"""Independent checks of the measured-moment bounds and conformal ambiguity."""

from math import sqrt
import json
import numpy as np
import pytest

from . import timelike_volume as v


def test_envelope_and_width():
    t = np.linspace(0, sqrt(2), 301)
    z = np.sqrt(np.maximum(2 - t * t, 0))
    gap = (t - 1) ** 2 * (t + 2)
    for weights in (np.ones(len(t)), np.exp(7 * t), np.exp(-7 * t)):
        w = weights / weights.sum()
        j = 1.17
        m = 2.45
        r = v.shape(m, j, m * (t @ w) / v.U, j * (t**3 @ w))
        lo, hi = r["shape"]
        assert lo < 0.75 * j * (z**3 @ w) < hi
        assert abs(hi - lo - 0.75 * j * (gap @ w)) < 1e-12
    assert v.shape(1, 1, 1 / v.U, 1)["shape"] == [0.75, 0.75]


def test_synthetic_controls():
    d = v.read()
    archived = json.loads(v.OUT.read_bytes())
    assert archived["measured_v4_geometry"] is d["measured_v4_geometry"] is None
    assert d["held_sine"] == archived["held_sine"]
    for row, old in zip(
        d["synthetic_controls"], archived["synthetic_controls"], strict=True
    ):
        for k in row:
            if k == "inferred":
                for s in row[k]:
                    np.testing.assert_allclose(row[k][s], old[k][s], atol=2e-12, rtol=0)
            else:
                np.testing.assert_allclose(row[k], old[k], atol=2e-12, rtol=0)
        lo, hi = row["inferred"]["shape"]
        assert lo <= row["direct_shape"] <= hi
    a, b = d["synthetic_controls"]
    assert a["null"] == b["null"]
    assert a["one_percent"][1] < 1.095 < 1.168 < b["one_percent"][0]
    assert b["inferred"]["shape"][0] > 1.2126
    assert b["inferred"]["shape"][1] < 1.232
    assert abs(a["slower_chord"][1] - b["slower_chord"][1]) > 0.23
    # With mass proportional to 1/N the timelike Hamiltonian sees N*m=1
    # (in units of the rim mass). Every refractive factor then equals one.
    x = np.linspace(0, 1, 41)
    N = 1 + 0.4 * x * x * (1 - x * x)
    np.testing.assert_allclose(np.sqrt(2 - (N * (1 / N)) ** 2), 1, rtol=1e-14)


def test_moment_controls():
    for args in ((1, 1, 0, 1), (1, 1, 1, 2), (1, 1, sqrt(2), 0.93), (1, 1, np.nan, 1)):
        with pytest.raises(ValueError):
            v.shape(*args)
    with pytest.raises(ValueError):
        v.error_box(1, 1, 1, 1, 1)


def test_flat_reference_first_variation():
    # B' for N=1+lam x²(1-x²) at fixed optical radius is 9(1/5−1/7).
    for delta in (1e-4, 1e-5):
        mt, jt = v.moments(delta, 0.5)
        r = v.shape(4 / 3, 4 / 3, mt, jt)
        assert 0 < r["width_factor"] < 0.2 * delta**2
        assert max(abs((b - 1) / delta - 18 / 35) for b in r["shape"]) < delta


def test_angles_only():
    from .test_timelike_rays import integrate

    for row in v.read()["synthetic_controls"]:
        lo, hi = row["angles_only"]
        assert lo - 1e-12 <= row["direct_shape"] <= hi + 1e-12
        assert hi - lo < 0.025
        _, js = integrate(row["lam"], 1 / 3, 40)
        assert abs(js - row["third_angle"]) < 1e-10
    for z in np.linspace(0, 1.414, 150):
        t = (2 - z * z) ** 1.5
        s = (1.5 - 0.5 * z * z) ** 1.5
        a, b = v.directions(4 / 3, 4 * t / 3, 4 * s / 3)
        assert a - 1e-13 <= z**3 <= b + 1e-13
    with pytest.raises(ValueError):
        v.directions(1, 1, 1.1)
