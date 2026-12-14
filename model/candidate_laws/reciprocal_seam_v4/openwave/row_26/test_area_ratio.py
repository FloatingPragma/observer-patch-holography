"""Check the records and geometry independently of the choice of area rule."""

from itertools import product
import json
from math import exp, log, sqrt
import numpy as np
import pytest
from scipy.integrate import quad
from . import area_ratio as m, patch_charge, patch_exterior


def test_three_preparations():
    receipt = json.loads(m.OUT.read_text())
    data = m.run()
    assert (
        receipt["source"]
        == data["source"]
        == json.loads(patch_charge.OUT.read_text())["source"]
    )
    for name, row in data["follow_up"].items():
        for field, v in row.items():
            np.testing.assert_allclose(
                v, receipt["follow_up"][name][field], atol=3e-14, rtol=0
            )
        two, four, six = row["repeat_at_0"]
        alt = patch_exterior.exterior(four, six)
        assert abs(alt["expected_repeat_two"] - two) < 3e-14
        np.testing.assert_allclose(
            alt["inferred_weights"], row["branch_weights"], atol=3e-14, rtol=0
        )
    assert (
        data["proper_volume"]
        is data["calibrated_area"]
        is data["v4_angular_radar"]
        is None
    )
    for key, predictions in data["conditional_area_predictions"].items():
        for field, v in predictions.items():
            np.testing.assert_allclose(
                v,
                receipt["conditional_area_predictions"][key][field],
                atol=5e-14,
                rtol=0,
            )


def test_offset_and_gain_cancel():
    data = json.loads(m.OUT.read_text())
    xs = [row["measured_contrasts"][1] for row in data["follow_up"].values()]
    for rule in ["reciprocal", "product"]:
        item = data["conditional_area_predictions"][rule]
        lo, hi = item["fraction_with_contrast_error"]
        a, b = item["synthetic_flat_radar_fraction"]
        assert a < lo < item["predicted_fraction"] < hi < b
        assert (
            (0.318 < a and b < 0.335)
            if rule == "reciprocal"
            else (0.263 < a and b < 0.285)
        )
        for signs in product((-1, 0, 1), repeat=3):
            v = [x + s * 0.0003 for x, s in zip(xs, signs, strict=True)]
            f = [11 + 7 * (1 / t if rule == "reciprocal" else -log(t)) for t in v]
            assert lo - 1e-13 <= (f[0] - f[1]) / (f[0] - f[2]) <= hi + 1e-13
    with pytest.raises(ValueError):
        m.bracket([(1, 2), (1, 1.5), (0.5, 0.7)])


def test_independent_annuli():
    # Integrate outbound rays directly from conserved angular momentum.
    a, b, g = 0.46, 0.50, 0.79
    for r, k in product((0.6, 3), (-0.18, 0, 0.61)):

        def ray(s):
            def integrand(u):
                w = r * exp(k * u)
                return 1 / sqrt(1 - (s * r / w) ** 2)

            t = quad(integrand, 0, 1)[0]
            phi = quad(lambda u: s * integrand(u) / (r * exp(2 * k * u)), 0, 1)[0]
            return t, phi

        assert exp(k) >= g
        t0, p0 = ray(a)
        t1, p1 = ray(b)
        q = (t1 - t0) / (p1 - p0)
        low, high = m.sine_bounds(a, b, g)
        assert low < q / r < high
        for i, j, d, e in product((-1, 1), repeat=4):
            lo, hi = m.radius_interval(
                (t1 - t0) * (1 + d * 0.0002),
                (p1 - p0) * (1 + e * 0.0002),
                a + i * 0.00002,
                b + j * 0.00002,
                g,
                0.00002,
                0.0002,
            )
            assert lo <= r <= hi
            assert hi / lo < 1.00191
        # One unaccounted differential delay corrupts the area.
        wrong = m.radius_interval(1.01 * (t1 - t0), p1 - p0, a, b, g, 0.00002, 0.0002)
        assert r < wrong[0]


def test_edge_and_failure_controls():
    for a, b, g in ((0.1, 0.15, 0.7), (0.46, 0.50, 0.79), (0.2, 0.89, 0.9)):
        lower, upper = m.sine_bounds(a, b, g)

        def weight(s):
            return (1 - (s / g) ** 2) ** (-1.5)

        assert lower < upper < b
        assert abs(quad(lambda s: (s - upper) * weight(s), a, b)[0]) < 1e-13
    for args in [
        (0, 1, 0.46, 0.5, 0.79, 0, 0),
        (1, 1, 0.46, 0.5, 0.49, 0, 0),
        (1, 1, 0.46, 0.5, 0.79, 0.03, 0),
    ]:
        with pytest.raises(ValueError):
            m.radius_interval(*args)
