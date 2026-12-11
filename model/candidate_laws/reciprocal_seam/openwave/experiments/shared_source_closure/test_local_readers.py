"""Independent small-matrix and finite-probability checks for the new receipts."""

from fractions import Fraction as Q
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.experiments.shared_source_closure.boundary_readers import (
    orbit,
)
from model.candidate_laws.reciprocal_seam.openwave.experiments.shared_source_closure.leaf_phase import (
    checked_fringe,
)

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_bytes())


def test_whole_sphere_bridge_references():
    result = read("absolute-bridge.json")
    assert result["archive_component_charge_thirds_before_after"] == [-2333, -2333]
    assert result["owners"] == 5120 and result["source_component_owners"] == 5113
    total = 0
    for row in result["balanced_panels"]:
        left, right = row["dressings"]
        assert set(left["donors"]).isdisjoint(right["donors"])
        assert left["initial_squared_flux"] != right["initial_squared_flux"]
        assert left["whole_field"] == right["whole_field"]
        for arm in (left, right):
            total += arm["branches"]
            assert sum(Q(r["probability"]) for r in arm["whole_field"]) == 1
            assert all(
                r["twice_gap"] == 9 * r["charged_leaves"] for r in arm["whole_field"]
            )
    assert total == 120


def test_two_guard_modular_gaps():
    rows = {
        tuple(x["stocks"]): x for x in read("modular-clocks.json")["clock_comparisons"]
    }
    assert len(rows) == 20
    moving = rows[0, 4]
    assert moving["reversed_to_forward_odds"] == ["3", "2", "5/3"]
    assert (
        rows[5, 6]["positive_to_negative_gap_ratio"]
        == moving["positive_to_negative_gap_ratio"]
    )
    assert rows[0, 1]["reversed_to_forward_odds"] == ["2", "2", "2"]
    rho = np.diag([3 / 8, 5 / 8])
    swap = np.array([[0, 1], [1, 0]])
    assert np.linalg.norm(swap @ rho - rho @ swap) > 0
    assert np.allclose(
        np.diag(np.log(np.diag(rho))) @ rho, rho @ np.diag(np.log(np.diag(rho)))
    )


def test_two_charge_fringe_against_whole_hamiltonian():
    # The two minus signs of the charged orientations come from the two
    # independent strict writes; the common collar ket has unit norm.
    psi = np.array([1, -1, -1, 1], complex) / 2
    charges = [(u, v) for u, v in product((0, -3), repeat=2)]
    hamiltonian = np.diag([(u * u + v * v) / 108 for u, v in charges])
    for dwell in (0, 2, 5, 7, 11):
        evolved = expm(-1j * dwell * hamiltonian) @ psi
        expected = 4 * evolved[0].conjugate() * evolved[-1]
        assert abs(checked_fringe([0, 0], dwell) - expected) < 1e-13


def test_exchange_clock_and_forest():
    s = np.array([[0, 1], [1, 0]])
    gen = (np.eye(2) - s) / 2
    record = read("boundary-readers.json")
    assert record["resolving_single_ports"] == [0]
    assert record["dual_port_TV"] == {"0": 19, "1": 9}
    (sample,) = record["unequal_fringe"]
    for a, expected in zip(
        record["clock_actions_over_pi"], sample["positive_fringe"], strict=True
    ):
        u = expm(-1j * np.pi * float(Q(a)) * gen)
        assert abs(abs(u[1, 0]) ** 2 - float(Q(expected))) < 1e-13
    assert all(Q(x) == 0 for x in sample["negative_fringe"])
    assert orbit(((0, 1), (1, 2)), (4, 4, 5)) == 3
    assert orbit(((0, 1), (1, 2)), (4, 5, 6)) == 6


def test_boundary_code_from_joint_first_variations():
    # Different readout and earlier acquisition: use the joint and interior
    # entropy derivatives, without the new exterior reader's code-length table.
    panels = read("native-balls.json")["menus"]
    home = panels["local_history_and_initial_Gauss"]["exp_132_dS_prime_exponents"]
    joint = panels["also_first_exterior_birth_sign"]["exp_132_dS_prime_exponents"]
    expected = (Q(joint.get("2", 0)) - Q(home["2"])) / 4
    messages = read("outside-bit.json")["calibrated_messages"]
    assert messages["first_collar"]["arm_difference_by_log_prime"] == {
        "2": str(expected)
    }
    assert expected == -Q(1, 2)
    assert all(
        not messages[k]["arm_difference_by_log_prime"]
        for k in ("second_collar", "blank", "shuffled")
    )


def test_exterior_completion_ceiling():
    result = read("outside-bit.json")
    messages = result["calibrated_messages"]
    assert messages["rim_charge"] == messages["first_collar"]
    assert result["ordinary_openings_by_charge_and_first_sign"] == [
        {"charge_thirds": -3, "collar_sign": 2, "openings": 66},
        {"charge_thirds": 0, "collar_sign": -2, "openings": 66},
    ]
    rim = messages["rim_charge"]
    assert rim["histories_by_completion_count"] == {"1": 256, "2": 400}
    assert rim["ordinary_joint_probabilities"] == {"1/1056": 1056}
    assert rim["reference_is_proportional_to_completions"]
    for control in ("rim_flux", "second_collar", "blank", "shuffled"):
        assert not messages[control]["reference_is_proportional_to_completions"]
    assert result["rim_completion_probabilities"] == {
        "positive": {"1": "1"}, "negative": {"1": "1/2", "2": "1/2"}
    }
    completions = np.repeat([1., 2.], [256, 400])
    assert completions.sum() == 1056
    ordinary = completions / completions.sum()
    assert ordinary.sum() == pytest.approx(1)
    # Include a concentrated preparation on one of each kind of history, a
    # uniform interior preparation and an asymmetric positive preparation.
    for weights in (np.eye(1, 656, 0)[0], np.eye(1, 656, 256)[0],
                    np.ones(656), np.arange(1, 657)):
        p = weights / weights.sum()
        active = p > 0
        entropy = -np.dot(p[active], np.log(p[active]))
        exterior = np.dot(p, np.log(completions))
        divergence = np.dot(p[active], np.log(p[active] / ordinary[active]))
        assert divergence >= 0
        assert entropy + exterior + divergence == pytest.approx(log(1056), abs=1e-12)


def test_source_composition_against_exchange_spectrum():
    receipt = read("source-composition.json")
    p = Q(receipt["one_negative_sign_probability"])
    for row in receipt["independent_and_repeated"]:
        n = row["panels"]
        assert Q(row["variance"]) == n * Q(30, 121)
        assert Q(row["same_seam_repeated_variance"]) == n * n * Q(30, 121)
        for held in row["held"]:
            action = held["action"]
            if n <= 2:
                # Unfold the native sharp-pair exchange into a single
                # three-dimensional Hilbert space per panel (one dark state).
                g = np.array([[0, 0, 0], [0, 0.5, -0.5], [0, -0.5, 0.5]])
                density = np.diag([1 - 2 * float(p), 2 * float(p), 0])
                if n == 2:
                    g = np.kron(g, np.eye(3)) + np.kron(np.eye(3), g)
                    density = np.kron(density, density)
                z = np.trace(density @ expm(-1j * action * g))
                assert abs(z - complex(*held["measured"])) < 1e-12
    # A positive geometry coefficient cannot turn the orbit's measured
    # positive log differences into the negative half-bit area target.
    for row in read("boundary-readers.json")["log_orbit_difference_by_log_prime"]:
        assert sum(float(Q(v)) * log(float(k)) for k, v in row.items()) > 0
    e = (2 - sqrt(3)) / (1 + sqrt(3))
    assert e == pytest.approx(0.09807621135)
    assert 2 - e == pytest.approx(sqrt(3) * (1 + e))
