"""Independent checks of the reported source, its aperture and the optical controls."""

import json
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent


def receipt(name):
    return json.loads((HERE / name).read_bytes())


def test_minimum_and_retained_information():
    arms = receipt("comparisons.json")["paired_guard_preparation"]
    report = receipt("native-balls.json")
    chosen = min(report["positive_balls"])
    assert chosen == [2, 1597173365, report["source_owners"]]
    assert set(report["ball"]) & set(arms["owners"]) == set(chosen[2])
    assert all(
        (a in report["ball"]) != (b in report["ball"])
        for a, b in report["exterior_electric_ports"]
    )
    assert len(report["exterior_electric_ports"]) == 8
    menus = report["menus"]
    assert menus["local_history_and_initial_Gauss"] == {
        "histories": 656,
        "exp_132_dS_prime_exponents": {"2": "2"},
        "total_variation_between_four_word_arms": "1",
    }
    assert menus["also_first_exterior_birth_sign"]["exp_132_dS_prime_exponents"] == {}
    assert (
        menus["boundary_electric_and_collar"]["total_variation_between_four_word_arms"]
        == "0"
    )


def test_two_ended_direction_control_survives_rounding():
    data = receipt("echo.json")
    trials = data["trials"]
    for arm in trials[:4]:
        assert arm["marks"] == trials[0]["marks"]
    assert trials[5]["marks"][0] is None
    assert (
        trials[6]["local_hands"][0]["interval"][0]
        > trials[0]["local_hands"][0]["interval"][1]
    )
    changed = data["unit_face_weight_control"]
    for before, after in zip(trials[0]["marks"], changed["marks"], strict=True):
        # Independent corner enumeration allows one full counter division
        # per signed difference, including the two quiet references.
        determinants = [
            (before[0] + a) * (after[1] + d) - (before[1] + b) * (after[0] + c)
            for a, b, c, d in product((-1, 1), repeat=4)
        ]
        assert min(determinants) > 0 or max(determinants) < 0
