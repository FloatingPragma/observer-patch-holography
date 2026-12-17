"""Check response, word counts, clock dependence and independent radial integrals."""

import json
from math import pi

import numpy as np
import pytest
from scipy.integrate import quad

from . import (
    lap_map,
    network,
    rim_boxes,
    rim_control,
    rim_filter,
    rim_positions,
    rim_sphere,
)


def saved(name):
    return json.loads((rim_boxes.HERE / f"rim_{name}.json").read_bytes())


def test_positive_kernel_from_permuted_tapes_and_corruption():
    rng = np.random.default_rng(7100)
    data = lap_map.samples()
    for trial in data["surveys"]:
        for panel in trial["panels"]:
            m = rim_filter.matrix(panel)
            z = np.array(panel["triples"])
            n = z.shape[-1]
            rows = z[:, :, rng.permutation(n)] * rng.choice([-1, 1], n)
            off = rim_filter.matrix({"triples": rows})
            r = rim_filter.estimate(off, data["scale"])
            cal = rim_filter.certify(off, data["scale"], r)
            assert cal["least_weight"] > cal["exact_weight_l1_radius"]
            with pytest.raises(ValueError):
                rim_filter.certify(np.zeros_like(m), data["scale"], r)
            with pytest.raises(ValueError):
                rim_filter.certify(off, data["scale"], r, eps=1)
            r[-1] *= -1
            with pytest.raises(ValueError):
                rim_filter.certify(off, data["scale"], r)


def test_inhomogeneous_stopped_transfer_has_no_circulating_bias():
    # Fresh electric and curl recurrences, with nonzero momentum and
    # earlier forced steps. Use the trained weights as stored.
    rng = np.random.default_rng(137)
    for survey, row in zip(
        saved("filter")["levels"], network.read()["levels"][:2], strict=True
    ):
        _, _, b, c = network.incidence(row)
        t = c[:, 1:].toarray()
        corners = np.array(row["corners"])
        gain = 2 / (3 * corners)
        e = rng.normal(size=c.shape[0])
        r = rng.normal(size=c.shape[1])
        for i in range(15):
            e[7 * i % len(e)] += (-1) ** i
            r -= c.T @ e
            e += c @ (gain * r)
        steady = e - t @ np.linalg.solve(t.T @ t, t.T @ e)
        np.testing.assert_allclose(b.T @ e, b.T @ steady, atol=1e-11)
        end = survey["receivers"][0]["centre_write"]
        hist = [e.copy()]
        for _ in range(2 * end):
            r -= c.T @ e
            e += c @ (gain * r)
            hist.append(e.copy())
        series = np.array(hist)
        for rec in survey["receivers"]:
            idx = np.array(rec["offsets"])
            y = series[end - idx] + series[end + idx]
            estimate = np.average(y, axis=0, weights=rec["integer_weights"]) / 2
            np.testing.assert_allclose(steady, estimate, atol=2e-7, rtol=0)
            assert abs(np.mean(series, axis=0) - steady).max() > 1e-4


def test_positions_without_routing_information():
    raw = saved("readings")
    result = rim_positions.make()
    assert result["ranges"] == 50086
    assert result["maximum_frame_disagreement"] < 1e-6
    assert result["uncorrected_max_range_difference"] > 20
    for rep in result["panels"]:
        assert rep["range_lower"] > 0.024
        assert rep["position_radius"] < 0.00019
    raw["panels"][0]["horizon"] += 1
    with pytest.raises(ValueError, match="Clock"):
        rim_positions.recover(raw)


def test_three_areas_whole_grid_and_change_of_side():
    rec = rim_boxes.make()
    assert rec["scans"] == saved("boxes")["scans"]
    for step in rec["appointments"]:
        lo, hi = step["extreme_area_difference_interval"]
        assert 20.95 < lo < 21 < hi < 21.05
        assert step["maximum_area_error_without_rotation"] > 80
        for cut in step["boxes"]:
            assert (
                abs(
                    cut["mean_exterior_log_count"]
                    + cut["conditional_interior_entropy"]
                    - np.log(3)
                )
                < 1e-12
            )
    rng = np.random.default_rng(12345)
    for _ in range(10):
        # A signed displacement with random subcell offset.
        u = rng.uniform(-1, 1, size=(3, 3))
        q = (1, 2, 3)
        small = u * 0.41
        scan = rim_boxes.scan(small, q)
        slope, bias, area = rim_boxes.calibration(small, q)
        np.testing.assert_allclose(
            np.mean(scan["outside_counts_by_orientation"], axis=0)
            / scan["translations_each"],
            slope * area + bias,
            atol=1e-12,
        )
    with pytest.raises(ValueError):
        rim_boxes.calibration(np.ones((2, 3)), (1, 1, 1))


def angular(k, r, d):
    # Direct averaging over radial offset and angular cosine about the
    # launch holder. This does not use the bisecting-plane formula.
    if d == 0:
        return 0.0
    s = rim_sphere.sc

    def integrand(x):
        sx, cx = s(k, x)
        sd, cd = s(k, d)
        c = s(k, r)[1]
        if not k:
            threshold = (r * r - x * x - d * d) / (2 * x * d)
        else:
            threshold = (cx * cd - c) / (k * sx * sd)
        return 4 * pi * sx * sx * max(0, min(1, (1 - threshold) / 2))

    return quad(integrand, 0, r, points=[abs(r - d)], epsabs=1e-11)[
        0
    ] / rim_sphere.volume(k, r)


def test_lens_at_fixed_proper_volume_and_flat_derivative():
    r = rim_sphere
    for d in (0.1, 1.0, 1.7, 2.2, 3.0, 3.7):
        data = []
        for k in (-0.25, -0.1, -1e-4, 0, 1e-4, 0.1, 0.25):
            R = r.radius(k)
            p = r.fraction(k, R, d)
            assert abs(p - angular(k, R, d)) < 1e-9
            data.append((r.area(k, R), p))
        assert (np.diff(data, axis=0) <= 1e-11).all()
        numerical = r.V0 * (data[4][1] - data[2][1]) / (data[4][0] - data[2][0])
        assert abs(numerical - r.slope(d)) < 2e-7
    assert r.fraction(0, 2, 4) == 1
    with pytest.raises(ValueError):
        r.fraction(1, 2, 1)


def test_actual_centres_and_rotated_queries():
    rec = rim_sphere.make()
    for data in rec["registered"]:
        assert data["inside_centres"] == 47
        assert data["any_weight_max_error_lower"] > 0.08
        assert 7 not in data["station_words"]
    for team in rec["scan"]["teams"]:
        assert team["max_difference"] < 0.0016
        assert team["max_unresolved_mass"] < 0.0005


def test_intervention_recovers_same_area_only_with_matched_flights():
    rec = rim_control.make()
    for v in rec["controls"].values():
        assert abs(np.diff(v["unmatched_nats"])[0]) > 0.02
        assert abs(np.diff(v["matched_nats"])[0]) < 1e-12
    assert abs(rec["common_21_area_loss_nats"] - 21 * rec["common_slope_box"]) < 1e-12
    assert rec["common_21_area_loss_nats"] > 0.046
