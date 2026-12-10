"""Tests of the loop phase record: the receipt, the pre-registered criteria and every control.

    python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_31/loop_phase/test_loop_phase.py

The module recomputes the whole experiment once (about one minute) and writes nothing.
"""
import json
import random
import shutil
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import loop_phase as lp  # noqa: E402

LOW, UP, COL = "lower weak single", "upper weak single", "colour single"


@pytest.fixture(scope="module")
def result():
    return lp.compute()


@pytest.fixture(scope="module")
def receipt():
    return json.loads(lp.RECEIPT.read_text())


def rows(result, design, stock):
    return [c["designs"][design][stock] for c in result["carriers"].values()]


def test_receipt_equals_recomputation(result, receipt):
    loose = {"vacuum_residual_under_one_step", "largest_deviation_closed_minus_brute"}
    assert [d for d in lp.same(receipt, result) if d.rsplit("/", 1)[-1] not in loose] == []
    assert receipt["inputs_sha256"] == {path: lp.digest(lp.ROOT / path) for path in lp.INPUTS}


def test_every_preregistered_criterion_holds(result, receipt):
    assert result["criteria"] == receipt["criteria"]
    assert all(result["criteria"].values())
    prereg = json.loads((HERE / "prereg.json").read_text())
    stated = set(prereg["criteria_fixed_before_the_run"]) | set(prereg["controls_that_can_fail"])
    assert {name.split("_")[0] for name in stated} == {"A1", "A2", "A3", "A4", "A5", "A6", "K1", "K2", "K3", "K4",
                                                       "K5", "K6"}


def test_level1_chart_matches_the_anchors_on_record():
    chart = lp.level1_chart()
    assert (len(chart.owners), chart.S, chart.Fn, chart.pentagons) == (80, 105, 27, 12)
    assert chart.bridges == [(0, 16), (12, 16), (17, 19), (45, 65)]
    assert sum(chart.area) == 40 and sum(1 for c in chart.corners if c == 6) == 11
    face, sense = lp.face_of_route(chart, [(66, 28), (28, 18), (18, 1), (1, 25), (25, 66)])
    assert face is not None and chart.area[face] == F(5, 6) and sense in (1, -1)


def test_step_equals_the_registered_face_step_on_the_cell():
    cell = lp.cell_chart()
    reg, rng = cell.registered, random.Random(20261210)
    w = {e: F(rng.randint(-9, 9), rng.randint(1, 5)) for e in reg.edges}
    field = reg.field(w)
    E, b = tuple(w[e] for e in reg.edges), [F(0)] * cell.Fn
    for _ in range(4):
        field.step(F(1, 3))
        E, b = cell.step(E, b)
        assert E == tuple(field.read(*e) for e in reg.edges)
        assert b == [field._magnetic[f] for f in reg.faces]


def test_A1_the_reading_moves_with_the_setting(result):
    for r in rows(result, "D2 prompt", LOW):
        s = r["settings"]
        assert abs(s["forward"]["quadrature"] - s["reverse"]["quadrature"]) >= 0.01
        assert len({(s[n]["in_phase"], s[n]["quadrature"]) for n in lp.SETTINGS}) == 3


def test_A2_phase_is_charge_times_flux_over_kappa(result):
    for stock in lp.STOCKS:
        for c in result["carriers"].values():
            r = c["designs"]["D2 prompt"][stock]
            start = c["readings_of_S_at_the_start_of_P"]
            w = c["enclosed_face"]["route_runs_in_its_sense"]
            for name in lp.SETTINGS:
                flux = F(start[name]["flux_of_the_enclosed_face_thirds"])
                assert F(r["settings"][name]["kappa_theta"]) == w * r["charge_thirds"] * flux
                assert r["settings"][name]["kappa_theta"] == r["settings"][name]["kappa_theta_from_seam_records"]


def test_K1_zero_charge_reads_the_null(result):
    for c in result["carriers"].values():
        for design in c["designs"].values():
            for s in design[UP]["settings"].values():
                assert (s["in_phase"], s["quadrature"], s["V"], s["kappa_theta"]) == (1.0, 0.5, 1.0, "0")


def test_A3_phase_is_proportional_to_the_charge(result):
    for low, col in zip(rows(result, "D2 prompt", LOW), rows(result, "D2 prompt", COL), strict=True):
        for name in ("forward", "reverse"):
            assert F(col["kappa_theta_minus_blank"][name]) == F(-1, 3) * F(low["kappa_theta_minus_blank"][name])
            assert F(low["kappa_theta_minus_blank"][name]) != 0


def test_A4_delayed_crossing_reads_the_action_difference_on_record(result):
    assert result["exchange_action_difference_on_record"] == "-E*h*q"
    for stock in lp.STOCKS:
        for r in rows(result, "D3 delayed crossing", stock):
            assert r["kappa_theta_minus_blank"] == r["prediction_minus_q_h_seam_difference"]


def test_A5_reversal_and_equal_visibility(result):
    for c in result["carriers"].values():
        for design in c["designs"].values():
            for r in design.values():
                d = r["kappa_theta_minus_blank"]
                assert F(d["forward"]) == -F(d["reverse"])
                assert len({s["V"] for s in r["settings"].values()}) == 1


def test_K2_planted_gradient_leaves_the_loop_phase(result):
    for stock in lp.STOCKS:
        for r in rows(result, "D2 prompt", stock):
            for name in lp.SETTINGS:
                assert r["kappa_theta_with_planted_gradient"][name] == r["settings"][name]["kappa_theta"]


def test_K2_gradient_does_move_an_open_route():
    """The control can fail: on a route that does not close, the same gradient changes the number."""
    cell = lp.cell_chart()
    _, G, _ = cell.matrices()
    phi = tuple(F((7 * i * i + 3 * i) % 11, 23) for i in range(12))
    grad = tuple(sum(F(int(G[s, i])) * phi[i] for i in range(12) if G[s, i]) for s in range(cell.S))
    B = lp.word(cell, {(0, 5): -3, (0, 1): 3})
    open_route = lp.route_kicks(cell, [(1, 7), (7, 0)], lp.WEAK_DOWN, [1, 1])
    assert lp.phase_kappa_from_records(cell, B, [], open_route, gauge=grad) != \
        lp.phase_kappa_from_records(cell, B, [], open_route)


def test_K3_registered_lift_reads_one_value_at_three_settings(result):
    unit = result["registered_lift_unit_weight_cell"]
    for design in unit.values():
        assert design[LOW]["forward"] == design[LOW]["blank"] == design[LOW]["reverse"] == ["1/2", "1/2"]
        assert design[UP]["forward"] == design[UP]["blank"] == design[UP]["reverse"] == ["1", "1/2"]
    assert all(result["registered_lift_equals_premise_receipt"].values())


def test_K4_the_coefficient_is_the_declared_action_unit(result):
    for c in result["carriers"].values():
        for design in c["designs"].values():
            for r in design.values():
                for s in r["settings"].values():
                    assert abs(s["at_kappa_36"]["theta_rad"] - s["theta_rad"] / 2) < 1e-11
    for r in rows(result, "D2 prompt", LOW):
        assert r["settings"]["forward"]["at_kappa_36"]["V"] > r["settings"]["forward"]["V"]


def test_A6_K5_K6_second_method(result):
    for name in ("theta", "tetra_cut_added_after_prereg"):
        second = result["second_method"][name]
        assert second["vacuum_residual_under_one_step"] < 1e-9
        assert second["largest_deviation_closed_minus_brute"] <= 1e-6
        assert second["planted_sign_reversed_largest_deviation"] >= 0.01
        assert second["planted_kappa_doubled_largest_deviation"] >= 0.01
        for joint in second["joint_reader_lower_weak_single"].values():
            assert joint["largest_departure_of_the_modulus_from_one"] <= 1e-6
            assert joint["largest_phase_difference_between_settings"] <= 1e-6


def test_brute_force_resolves_a_wrong_vacuum():
    """A further control that can fail: the closed form with the cross covariance of the vacuum dropped has to
    miss the brute force in the calendar design."""
    chart = lp.tetra_cut_chart()
    vac = lp.Vacuum(chart)
    build, incident = lp.brute_cases(chart, "tetra_cut")
    alt0, alt1 = build(lp.WEAK_DOWN)["D2 calendar"]
    brute = lp.Brute(chart, lp.KAPPA, 30)
    z = brute.overlap(incident(1), alt0, alt1)
    good = vac.visibility(chart, alt0, alt1, lp.KAPPA)
    vac.Z = np.zeros_like(vac.Z)
    wrong = vac.visibility(chart, alt0, alt1, lp.KAPPA)
    assert abs(good - abs(z)) < 1e-6 < abs(wrong - abs(z))


def test_collider_chart_and_vacuum_agree(result, tmp_path):
    """Second source for the Level 1 chart and vacuum: the pair-field code of the Large Defect Collider, which
    rebuilds the sphere from the registered seed. Skipped without the checkout beside this repository or Node."""
    ldc = lp.ROOT.parent / "large-defect-collider" / "science" / "pair_field"
    if not (ldc / "export_pairs.mjs").exists() or shutil.which("node") is None:
        pytest.skip("no Collider checkout or no Node")
    subprocess.run(["node", str(ldc / "export_pairs.mjs"), str(tmp_path), "1"], check=True, stdout=subprocess.DEVNULL)
    import importlib.util

    def load(name):
        spec = importlib.util.spec_from_file_location(f"ldc_pair_field_{name}", ldc / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    sys.dont_write_bytecode = True
    ldc_chart, ldc_model = load("chart"), load("model")
    chart =ldc_chart.build_chart(json.loads((tmp_path / "pairs_L1.json").read_text()))
    field = ldc_model.Field(chart)
    route = [(66, 28), (28, 18), (18, 1), (1, 25), (25, 66)]
    faces = set.intersection(*[set(chart.C[ldc_chart.seam_between(chart, a, b)[0]].indices.tolist()) for a, b in route])
    assert len(faces) == 1
    f = faces.pop()
    _, _, P = field.vacuum()
    level1 = result["carriers"]["Level 1 sphere, route (1, 18, 28, 66, 25)"]
    for stock, q in ((LOW, 3.0), (COL, 1.0)):
        mine = level1["designs"]["D2 prompt"][stock]["settings"]["blank"]
        assert abs(np.exp(-q * q * P[f, f] / (2 * 18.0)) - mine["V"]) < 1e-10
        assert abs(np.exp(-q * q * P[f, f] / (2 * 36.0)) - mine["at_kappa_36"]["V"]) < 1e-10
    assert abs(field.h ** 2 * field.w[-1] - level1["chart"]["h2_w_max"]) < 1e-10
