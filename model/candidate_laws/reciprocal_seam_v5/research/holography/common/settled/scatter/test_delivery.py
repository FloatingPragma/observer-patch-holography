"""End-to-end checks on preserved price, angular sign and modular interval."""

import json
from math import exp, log, pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..journey.test_readings import assert_same
from . import delivery as d
from . import echo as e
from . import modular as m
from . import path
from . import phase as p
from . import shells as s


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def test_delivery_counts():
    rec = d.run()
    assert_same(rec, read("delivery"))
    assert rec["initial_word"] == read("receipt")["first_three_word_codes"][0]
    for row in rec["unit_interventions"] + rec["axes_p_half"]:
        odd = row["odd_plus"] + row["odd_minus"]
        assert row["elsewhere"] + row["even"] + odd == row["offered"]
        assert odd == row["odd_among_changed"] + row["odd_among_unchanged_BD"]
        assert abs(odd / row["bd"] - 0.125) < 0.0001
    for row in rec["radii"]:
        assert abs(row["forecast"] - row["arrival"]) < row["paired_cost_bound"]
        assert abs(row["sharp_AC"]) + abs(row["late_mark"]) < 0.0003
    north = np.array(rec["held_north_excess_xyz"])
    target = np.array(rec["forecast_north_excess_xyz"])
    assert abs(north - target).max() < 0.001
    assert north[2] > 0.19 and abs(rec["same_early_tag_control"][2]) < 0.01


def test_both_active_launches_from_full_word():
    for settings in p.codes():
        seq = p.word(settings)
        v = np.array([[1, 0, 0, 0], [0, 1, 0, 0]], complex)
        for n in settings:
            s.step(v, np.array([n, n]))
        u = s.angular(v)
        op = p.raw(seq)
        for k, a in enumerate("XYZ"):
            final = path.walk(path.analyze(a)) @ op
            # Directly test the sharp launch and the symmetric idle alternative.
            for launch, expected in (
                (p.I[:, 0], 1 / 8),
                (p.I[:, 1], 1 / 8),
                (d.idle(), 0),
            ):
                w = final @ launch
                ans = [np.vdot(w, d.branches(j)[2] @ w).real / 4 for j in range(4)]
                assert abs(sum(ans) - expected) < 1e-11
                assert abs(sum(ans[:2]) * 2 - expected * (1 + u[0, k])) < 1e-11
            # On the full modular code both active rails are independently priced.
            for index, launch in enumerate(e.basis(e.COMPLEMENT).T):
                w = final @ e.pulse(e.RIGHT) @ e.pulse(e.LEFT) @ launch
                odd = [np.vdot(w, d.branches(j)[2] @ w).real / 4 for j in range(4)]
                if index == 2:
                    assert abs(sum(odd)) < 1e-11
                else:
                    assert abs(sum(odd) - 0.25) < 1e-11
                    assert abs(8 * sum(odd[:2]) - 1 - u[index, k]) < 1e-11


def test_full_coherent_code():
    report = e.run()
    assert_same(report, read("echo"))
    assert report["readout_singular"][-1] > 0.38
    assert abs(report["spectrum_gap"] - log(2)) < 0.001
    assert abs(report["measured_angle"] - pi / 2) < 0.001
    assert abs(report["modular_step"] - report["predicted_step"]) < 0.002
    assert 2 * 70 * exp(-2 * e.TRIALS * 0.0008**2) < 1e-6
    for series in report["banks"].values():
        for run in series:
            for case in run["comparisons"]:
                np.testing.assert_allclose(
                    np.array(case["open_counts"]) / e.TRIALS, [0.5, 1], atol=0.0008
                )
                np.testing.assert_allclose(
                    np.array(case["mark_counts"]) / e.TRIALS, [0.5, 0.5], atol=0.0008
                )
    bare = report["banks"]["swapped"][0]
    np.testing.assert_allclose(
        bare["interval_price_in_k_means"], [14, 14, 0], atol=1e-10
    )
    for run in report["banks"]["complement"]:
        np.testing.assert_allclose(
            run["interval_price_in_k_means"], [2, 2, 0], atol=1e-10
        )


def test_generator_for_arbitrary_relative_phase_and_blank():
    gen = p.gen(e.LEFT) + p.gen(e.RIGHT) - 2 * p.E * p.I
    code = e.basis(e.COMPLEMENT)
    for word in p.codes():
        arrival = p.raw(p.word(word)) @ code
        for t in (0.26, 0.71, 1.0, 2.3):
            expected = np.diag(np.exp(-1j * t * e.K * np.array([2, 2, 0])))
            np.testing.assert_allclose(
                expm(-1j * t * gen) @ arrival, arrival @ expected, atol=1e-10
            )
        effects = e.reader()
        np.testing.assert_allclose(effects[:3].sum(axis=0), np.eye(3), atol=1e-12)


def test_modular_readout_cost():
    result = m.run()
    assert_same(result, read("modular"))
    assert abs(result["mean_r2_labeled"] - 0.6) < 0.005
    assert abs(result["mean_r2_blind"] - 0.2) < 0.005
    for i in result["weighted"]:
        assert (
            abs(i["exact_for_words"] - i["action_per_modular_unit"]) < i["slope_error"]
        )
        assert i["without_label"] - i["action_per_modular_unit"] > 0.03
