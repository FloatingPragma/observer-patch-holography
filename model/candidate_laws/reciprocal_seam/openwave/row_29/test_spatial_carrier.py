"""Address and source controls for the finite screen translation measurement."""

from copy import deepcopy
from fractions import Fraction

from model.candidate_laws.reciprocal_seam.openwave.row_29 import spatial_carrier as study


def test_native_gateway_incidence_and_missing_rings():
    _, charts = study.camera_charts()
    archived, all_gateways = charts.values()
    assert len(archived.edges) == 1148
    assert len(all_gateways.edges) == 1296
    assert set(archived.edges) <= set(all_gateways.edges)
    assert archived.charge_paths == all_gateways.charge_paths
    booked = [study.source(chart)[0] for chart in (archived, all_gateways)]
    assert all(booked[0].read(*e) == booked[1].read(*e) for e in archived.edges)
    assert all(booked[1].read(*e) == 0 for e in set(all_gateways.edges) - set(archived.edges))
    assert all(all_gateways.faces[uv] == ring for uv, ring in archived.faces.items())
    assert list(map(len, archived.interiors())) == [188, 10, 0]
    assert list(map(len, all_gateways.interiors())) == [396, 330, 270, 216, 168, 126, 90, 60, 36, 18, 6, 0]


def test_repeated_closed_bookings_and_signed_tour():
    _, charts = study.camera_charts()
    chart = charts["archived_enrollment"]
    parked, stocks, routes, _ = study.source(chart)
    center = min(chart.interiors()[1])
    faces = list(chart.faces)
    # Twice round one central rim, or once in reverse, gives opposite signed local magnetic readings.
    for turns in (2, -1):
        field = study.prepare_wave(chart, parked, stocks, routes, {center: turns})
        uninterrupted = list(study.magnetic_records(deepcopy(field), chart, 2))
        on, = study.magnetic_records(field, chart, 1)
        following, = study.magnetic_records(field, chart, 1, initial=on)
        assert uninterrupted == [on, following]
        off, = study.magnetic_records(deepcopy(parked), chart, 1)
        observed = {uv: value - base for uv, value, base in zip(faces, on, off, strict=True) if value != base}
        u, v = center
        expected = {(u + a, v + b): turns for a, b in study.NEIGHBORS}
        expected[center] = -6 * turns
        assert observed == expected


def test_spatial_transfer_and_failed_extrapolation():
    record = study.result()
    first, rebooked = record["charts"].values()
    for chart in (first, rebooked):
        panels = {tuple(p["phase_quarter_turns"]): p for p in chart["experiments"]}
        fundamental, doubled = panels[1, 0], panels[2, 0]
        for panel, expected in ((fundamental, Fraction(7, 9)), (doubled, Fraction(5, 9))):
            a, b = map(Fraction, panel["predicted_response_per_unit_weight"][:2])
            assert b / (2*a) == expected
        assert panels[0, 0]["curl_eigenvalue"] == 0
        assert fundamental["disagreements_on_all_faces_at_successive_updates"] == panels[3, 0][
            "disagreements_on_all_faces_at_successive_updates"]
        assert all(p["first_failed_extension_outside_guard"]["update"] == 1 for p in panels.values())
    uniform, quarter = first["experiments"][:2]
    assert uniform["disagreements_on_all_faces_at_successive_updates"][:2] == [178, 188]
    assert quarter["disagreements_on_all_faces_at_successive_updates"][:3] == [165, 185, 188]
    quarter = rebooked["experiments"][1]
    expected = [rebooked["faces"] - n for n in rebooked["interior_counts_by_radius"][1:]]
    assert quarter["disagreements_on_all_faces_at_successive_updates"] == expected
