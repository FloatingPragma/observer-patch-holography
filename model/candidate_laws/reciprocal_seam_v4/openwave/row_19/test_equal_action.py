"""Check moment recovery, the two independent contrasts and a positive control."""

from itertools import product
import json
import numpy as np

from . import equal_action as m


def test_two_receivers_and_excess_energy():
    saved = json.loads(m.OUT.read_bytes())
    live = m.run()
    assert saved["inputs"] == live["inputs"]
    assert saved["measured_gravitating_mass"] is saved["surveyed_radii"] is None
    assert saved["row_faces"] == live["row_faces"]
    for cap in saved["row_faces"]:
        assert {40, 41, 33, 49} <= set(cap)
    # At launch the four displaced faces have unit area and no potential shift.
    moments = np.array([[1, 1, 1, 1], [1, 1, 1, 0.25], [1, -1, 0, 0.3]])
    energy = moments[:2].sum(axis=0)
    assert energy[0] == energy[1] and energy[3] == 0.625 * energy[2]
    theory = (
        np.array(
            [r["coefficients"] for r in json.loads(m.f.OUT.read_bytes())["caps"][1:3]]
        )
        @ moments
    )
    for data in (saved, live):
        np.testing.assert_allclose(data["slopes"], theory, rtol=0, atol=1e-12)
        assert max(data["error_73_with_tighter_squares"]) < 0.00088
        assert data["reader_124"]["error_per_slope"] == 0.0022


def test_all_error_corners():
    data = json.loads(m.OUT.read_bytes())
    base = np.array(data["slopes"])
    for name in ("reader_73", "reader_124"):
        r = data[name]
        e = r["error_per_slope"]
        gain = r["if_common_gain"]
        assert (
            r["sign_contrast_interval"][0]
            > 1.31
            > 1.19
            > r["redistribution_interval"][1]
        )
        lo, hi = gain["inferred_fractional_difference"]
        assert 0.0123 < lo < hi < 0.0688
        assert gain["inferred_fractional_difference_if_nonnegative"][0] > 0.0239
        for signs in product((-1, 1), repeat=8):
            x, y = base + e * np.array(signs).reshape(2, 4)
            a, b = r["sign_contrast_interval"]
            assert a - 1e-12 <= (y[0] - y[1]) / (x[0] - x[1]) <= b + 1e-12
            a, b = r["redistribution_interval"]
            assert (
                a - 1e-12 <= (y[3] - 0.625 * y[2]) / (x[3] - 0.625 * x[2]) <= b + 1e-12
            )
            k = max(x / y)
            assert k >= gain["radius_ratio_floor_if_nonnegative"] - 1e-12
            for ratio in (0, k, 1):
                z = y - ratio * x
                delta = (z[0] - z[1]) / z[2]
                assert lo - 1e-12 <= delta <= hi + 1e-12
                if ratio:
                    assert (
                        delta
                        >= gain["inferred_fractional_difference_if_nonnegative"][0]
                        - 1e-12
                    )


def test_countercontrol():
    # A true compact source with a shared price and changing second moment.
    mass = np.array([2, 2, 2, 1.25])
    moment = np.array([0.2, 0.4, 0.3, 0.1])
    radius = np.array([[1.0], [1.4]])
    true = radius * mass - moment / radius
    assert np.all(moment / mass < 1)
    for gains in ([1, 1], [7, 0.3]):
        rows = np.array(gains)[:, None] * true
        diffs = rows @ np.array([[1, -1, 0, 0], [0, 0, -0.625, 1]]).T
        assert np.all(diffs > 0) and abs(np.linalg.det(diffs)) < 1e-13
    z = true[1] - true[0] / 1.4
    assert abs(z[0] - z[1]) < 1e-14
