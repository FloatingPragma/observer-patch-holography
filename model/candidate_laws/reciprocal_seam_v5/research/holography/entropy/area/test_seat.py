"""Independent controls for the hand, conditional pulse response and geometry."""

import json
from dataclasses import replace

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.area import (
    seat,
)


def test_receipt():
    data = seat.result()
    assert json.loads((seat.HERE / "evidence.json").read_text()) == data
    rows = data["angles_and_hand"]
    assert [r["rank"] for r in rows] == [2, 3, 3, 3, 2]
    assert [r["recorded_hand_bits"] is None for r in rows] == [False] * 4 + [True]
    assert {r["arm_separation"] for r in rows} == {84}


@pytest.mark.parametrize(
    ("offset", "reason"), [(33, "hand"), (40, "exposures"), (43, "exposures")]
)
def test_reject_wrong_hand(offset, reason):
    owners = seat.records.read()
    route = seat.records.ROUTES[0]
    owners[route[0]]["rows.u8"][offset] ^= 1
    with pytest.raises(ValueError, match="archived " + reason):
        seat.check_chart(owners, route)


def test_coherent_success_stricter_than_label_counts(monkeypatch):
    actual = seat.boundary.terms

    def phase(a, b):
        return [
            (replace(t, amplitude=-t.amplitude) if b == 2 else t, p)
            for t, p in actual(a, b)
        ]

    monkeypatch.setattr(seat.boundary, "terms", phase)
    with pytest.raises(ValueError, match="label-dependent"):
        seat.identity_branches(0, 6, 0)


def test_unreported_gain_and_differential_gain():
    u = seat.arrows(30)
    a = seat.challenge(u, [0, 2, 8], 0)
    assert a == seat.challenge(0.76 * u, [0, 2, 8], 0)
    with pytest.raises(ValueError, match="calibrated"):
        seat.challenge(u @ np.diag([1, 1, 1.001]), [0, 2, 8], 0)


def test_analytic_gradients_with_independent_spatial_variations():
    u = seat.unit(seat.arrows(30))
    faces = seat.facets(u)
    _, _, da, dv = seat.geometry(u, faces)
    e = 1e-5
    for i in range(36):
        delta = np.zeros_like(u)
        delta.flat[i] = e
        plus = seat.geometry(u + delta, faces)
        minus = seat.geometry(u - delta, faces)
        for k, gradient in enumerate([da, dv]):
            assert (plus[k] - minus[k]) / (2 * e) == pytest.approx(
                gradient.flat[i], abs=4e-10
            )


def test_volume_alone_does_not_fix_area():
    n = seat.unit(seat.arrows(30))[[0, 2, 8]]
    a, v = seat.local_cell(n, [1, 1, 1])
    b, u = seat.local_cell(n, [1 / 4, 3, 4 / 3])
    assert u == pytest.approx(v, abs=1e-12)
    assert b > a


def test_two_static_fits_with_distinct_returns():
    s = seat.static(0.003)
    t = seat.static(0.03)
    assert s["area_ratio"] > t["area_ratio"]
    assert s["radar_time_ratio"] < t["radar_time_ratio"]
    k = 0.0003
    a = seat.static(k)
    assert (a["area_ratio"] - 1) / k == pytest.approx(-1 / 5, abs=1e-5)
    assert (a["radar_time_ratio"] - 1) / k == pytest.approx(7 / 30, abs=3e-5)


def test_finite_curvature_delay_area_ratio_from_independent_secants():
    for k in [0.003, 0.03, 0.2, 0.7]:
        l, r = seat.static(k - 0.0001), seat.static(k + 0.0001)
        t = np.log(r["radar_time_ratio"] / l["radar_time_ratio"])
        a = np.log(r["area_ratio"] / l["area_ratio"])
        assert -t / a == pytest.approx(
            seat.static(k)["negative_delay_to_area_log_slope"], abs=1.2e-6
        )
