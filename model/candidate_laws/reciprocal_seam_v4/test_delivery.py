"""Check the same physical stock, reciprocal return, terminal charts and refusals."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ..reciprocal_seam.candidate import PARAMETERS as PRIMARY
from ..reciprocal_seam.coupled.electric_audit import (
    held_pointers,
    operator_state_tables,
)
from ..reciprocal_seam.electric import swap_term
from . import cell, delivery, runner
from .candidate import PARAMETERS


def test_retained_primary_and_booked_menu():
    assert all(PARAMETERS[k] == v for k, v in PRIMARY.items())
    _, trials = operator_state_tables()
    h = np.array(cell.port_service())
    np.testing.assert_allclose(trials[1:25:2], expm(1j * np.pi * h / 6), atol=1e-13)
    np.testing.assert_allclose(trials[2:25:2], expm(-1j * np.pi * h / 6), atol=1e-13)


def test_return_flux_and_charge_drawn_from_driver():
    for i, qi in enumerate(cell.Q, 1):
        arrive = swap_term(i, 0, 0)
        assert (arrive.left, arrive.right, arrive.flux) == (0, i, -qi)
        for k, qk in enumerate(cell.Q, 1):
            return_leg = swap_term(0, k, arrive.flux)
            drive = qi - qk
            assert (return_leg.left, return_leg.right) == (k, 0)
            assert return_leg.flux == qk - qi
            assert return_leg.flux + cell.reference(i)[1][0] == qk
            assert -return_leg.flux == drive
            assert (drive == 0) == (qi == qk)


def test_joint_probabilities_by_explicit_flux_sectors():
    charts, trials = operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    for n in (1, 2, 4):
        arrival = cell.route(n)[1]
        p = np.mean(abs(arrival) ** 2)
        for c in (0, 30, 31, 119):
            raw = trials @ charts[c]
            for turn in (raw, charts[c].conj().T @ raw):
                expected = held_pointers(turn * arrival / np.sqrt(p), blades)
                np.testing.assert_allclose(
                    delivery.detect(turn, arrival, blades),
                    p * expected,
                    atol=1e-13,
                    rtol=0,
                )


def test_visibility_and_controls():
    data = delivery.run()
    runner.check(
        data, json.loads(Path(delivery.__file__).with_suffix(".json").read_bytes())
    )
    assert data["checked_probabilities"] == 120 * 157 * 24 * 2
    assert data["success"] + data["refused"] + data["no_arrival"] == pytest.approx(1)
    assert data["success"] == pytest.approx(cell.read(2)["conclusive"]["success"])
    assert data["booked"]["rank"] == data["filtered"]["rank"] == [9, 10, 12]
    assert data["free_then_booked"]["rank"] == [10, 10, 12]
    assert data["free_then_booked"]["joint_min"] > 0.006
    assert data["unfiltered_max_shift"] > 0.03
    assert data["copied_label"]["rank"] == [6, 6, 6]
    assert data["filtered"]["joint_min"] == pytest.approx(
        data["success"] * data["booked"]["joint_min"]
    )
