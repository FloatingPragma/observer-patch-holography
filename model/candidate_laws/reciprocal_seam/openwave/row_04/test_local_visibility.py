import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_04 import local_visibility as study


def test_either_missing_link_erases_the_booked_fringe():
    chart = study.aperture()
    path, _, _, _, limbs = study.prepare(chart, study.SOURCE, study.RECEIVER)
    for limb in limbs:
        for _ in range(3):
            limb.field.step()
    endpoints = path[0], path[-1]
    links = {chart.edges.index(tuple(sorted((a, b)))) for a, b in zip(path, path[1:])}
    complete = study.density_on(chart, limbs, endpoints, links, set())
    assert complete == sp.Matrix([[1, -1], [-1, 1]]) / 2
    for missing in links:
        assert study.density_on(chart, limbs, endpoints, links - {missing}, set()) == sp.eye(2)/2


def test_rotated_fringe_and_phase_loss_agree_with_counts():
    data = study.result()
    static, booked, loss = data["panels"]
    for panel in (static, booked):
        assert panel["faces_with_initial_differential_curl"] == 0
        for row in panel["readings"]:
            probabilities = list(map(sp.Rational, row["field_twist"]["opposite_probabilities"]))
            assert sum((2*p - 1)**2 for p in probabilities) == 1
            assert row["field_twist"]["visibility_interval_thousandths"][0] >= 900
            assert row["unread_copy"]["visibility_interval_thousandths"][1] <= 110
        assert panel["readings"][1]["field_twist"]["opposite_probabilities"] != ["1", "1/2"]
    assert loss["faces_with_initial_differential_curl"] > 0
    for row in loss["readings"][1:]:
        assert row["different_magnetic"] > 0
        assert row["coherent"]["opposite_probabilities"] == ["1/2", "1/2"]
        assert row["coherent"]["visibility_interval_thousandths"][1] <= 110
