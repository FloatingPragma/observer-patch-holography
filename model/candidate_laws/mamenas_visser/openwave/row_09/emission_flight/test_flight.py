import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import projector
from model.candidate_laws.mamenas_visser.openwave.row_09.emission_flight.source import (
    ordinary_receivers, source_and_split,
)
from model.candidate_laws.mamenas_visser.openwave.row_09.native_energy_transfer.__main__ import references


def test_splitter_uses_the_same_specimen_and_the_recorded_sign():
    p, rho, words = source_and_split("hot")
    assert abs(p - .5) < 1e-12
    np.testing.assert_allclose(rho, .25 * np.ones((2, 2)), atol=1e-13)
    for word in words:
        assert abs(word["path_X_per_start"] - word["splitter_sign"]/8) < 1e-13
    _, decohered, _ = source_and_split("hot", record_location=True)
    np.testing.assert_allclose(decohered, .25*np.eye(2), atol=1e-13)
    for arm in ("cold", "separate_delivery"):
        assert abs(source_and_split(arm)[0]) < 1e-13


def test_actual_lower_mode_and_blank_obey_the_divider_on_the_full_pair():
    (rays, energy), _ = references()[0]
    blank, emitted, upper = rays.T
    right, left = (emitted + upper)/math.sqrt(2), (emitted - upper)/math.sqrt(2)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    plus = (np.eye(36) + swap)/2
    divide = np.kron(projector(blank)+projector(left), projector(blank)+projector(right)) @ plus
    gather = np.kron(np.eye(6), projector(blank)) @ plus
    for ray in (right, left, emitted, (emitted + 1j*upper)/math.sqrt(2)):
        a, b = np.vdot(right, ray), np.vdot(left, ray)
        outgoing = divide @ np.kron(ray, blank)
        expected = (a*np.kron(blank, right) + b*np.kron(left, blank))/2
        np.testing.assert_allclose(outgoing, expected, atol=1e-13)
        np.testing.assert_allclose(gather @ expected, np.kron(ray, blank)/4, atol=1e-13)
    vacuum = np.kron(blank, blank)
    np.testing.assert_allclose(gather @ divide @ vacuum, vacuum, atol=1e-13)
    h = rays @ np.diag(energy) @ rays.conj().T
    assert abs(np.linalg.norm(h@projector(right) - projector(right)@h, ord=2) - energy[1]/2) < 1e-12


def test_raw_detector_totals_and_clock_branch_at_all_three_refinements():
    receipt = json.loads(Path(__file__).with_name("results.json").read_bytes())
    for lab in receipt["labs"]:
        rest_lo, rest_hi = lab["active_clock"][0]["frequency_interval"]
        for panel in lab["panels"]:
            for bank in panel["quadrature_banks"]:
                for axis in ("X", "Y"):
                    assert sum(bank[axis]) == receipt["shots_per_bank"]
                if panel["recorded_path"] or not panel["emitted_fraction"]:
                    assert max(abs(v) for v in bank["X_Y_per_start"]) < 1e-11
            if not panel["spectrum"]:
                continue
            for band in panel["spectrum"]:
                lo, hi = band["lower_lab_interval_99"]
                if panel["rest_turn"] and band["winding"]:
                    assert hi < rest_lo
                if not panel["rest_turn"]:
                    assert lo <= -abs(band["wave_number"]) <= hi
            e = panel["positions"][1]["moving_landed_clock_energy_given_admission"]
            assert 1.5 * rest_lo < e < 1.5 * rest_hi


def test_ordinary_material_and_exchanged_stocks_are_distinguished():
    control = ordinary_receivers()
    assert control["maximum_blank_probability_operator_error"] < 1e-13
    np.testing.assert_allclose(control["deliberate_delivery_exchange_readout_range"], [1., 1.], atol=1e-13)
