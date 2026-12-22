import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser.openwave.row_02.retained_stock import (
    instrument as experiment,
)


def test_entangled_material_and_reference_survive_all_recorded_paths():
    rng = np.random.default_rng(14819)
    psi = rng.normal(size=(9, 4)) + 1j * rng.normal(size=(9, 4))
    psi /= np.linalg.norm(psi)
    for (a, b, first, second), (weight, m) in experiment.paths().items():
        received = m @ psi
        assert np.isclose(np.linalg.norm(received) ** 2, weight)
        recovered = (a if first else 1) * (b if second else 1) * 4 * received
        np.testing.assert_allclose(recovered, psi, atol=5e-16)
    assert np.isclose(sum(w for w, _ in experiment.paths().values()), 1)


def direct_ring(coin, spin):
    """Two pairs on a periodic position array, with no intermediate projection."""
    wave = np.zeros((17, 2), complex)
    wave[6] = spin
    for _ in range(2):
        wave = wave @ coin.T
        plus = np.roll(wave @ experiment.SHIFT[0].T, 2, axis=0)
        minus = np.roll(wave @ experiment.SHIFT[1].T, -2, axis=0)
        wave = (plus + minus) @ coin.T
    return (abs(wave) ** 2).sum(axis=1)


def test_four_tick_return_matches_direct_unobserved_ring_for_arbitrary_incoming_rail():
    rng = np.random.default_rng(14831)
    for g in (0, 3e-6, 0.013, 0.27):
        coin = np.diag(np.exp(1j * np.array([-g, g])))
        for _ in range(4):
            spin = rng.normal(size=2) + 1j * rng.normal(size=2)
            spin /= np.linalg.norm(spin)
            truth = np.sin(2 * g) ** 2
            ring = direct_ring(coin, spin)
            deferred = experiment.flight(coin, spin)
            recorded = experiment.flight(coin, spin, observed=True)
            assert np.isclose(ring[6], truth, atol=5e-30, rtol=1e-9)
            np.testing.assert_allclose(
                ring[[2, 6, 10]], [deferred["-4"], deferred["0"], deferred["4"]]
            )
            assert np.isclose(
                recorded["+1,-1"] + recorded["-1,+1"], truth, atol=5e-30, rtol=1e-9
            )


def test_common_analyzer_receives_tag_and_interchanges_lines_under_selector_permutation():
    unitary = Rotation.from_rotvec([0.1, 0.03, -0.04]).as_matrix()
    rails = experiment.circular_basis(unitary)
    amp = np.array([1, 2j, 3]) / np.sqrt(14)
    data = {}
    for mode in ("common", "permuted_selector", "common_turn"):
        mixer = experiment.build(amp, unitary, mode)
        bins = []
        for j in (1, 2):
            psi = np.kron(np.eye(3)[:, j], rails[:, 0])
            p, loss = experiment.material_flight(mixer, rails, psi, False, False)
            assert 0 <= loss < 1
            bins.append(p["0"])
        data[mode] = bins
    np.testing.assert_allclose(
        data["common"], list(reversed(data["permuted_selector"]))
    )
    assert data["common"][0] < data["common"][1]
    np.testing.assert_allclose(data["common_turn"], data["common_turn"][::-1])


def test_native_recorded_and_coherent_phase_apparatus_on_complex_material():
    psi = np.array([1, 2j, 3]) / np.sqrt(14)
    for q in (-np.pi / 3, np.pi / 3):
        np.testing.assert_allclose(
            list(experiment.native_positions(psi, q).values()), [1 / 16] * 16
        )
        for mode, expected in (
            ("sector_record", 0.5),
            ("sharp_before_comparison", 0.5),
            ("coherent_between_signs", (1 + np.cos(np.pi / 2 + q)) / 2),
        ):
            terms = experiment.native_fringe(psi, q, mode)
            assert np.isclose(sum(terms), 1)
            assert np.isclose(terms[0] + terms[3], expected)


def test_all_emission_routes_and_position_outcomes_account_for_original_populations():
    packet = json.loads((Path(__file__).parent / "results.json").read_bytes())
    for station in packet["stations"].values():
        for chart, arm in station["charts"].items():
            predicted = packet["predicted"][chart]["middle_MeV"]
            base = arm["cohorts"][0]["middle_MeV_with_0p511_terminal"]
            assert base[0] < predicted < base[2]
            for bank in arm["cohorts"]:
                assert sum(bank["daughter_outcomes"]) == bank["original_upper_starts"]
                for role, route in bank["routes"].items():
                    receipt = bank["readings"][role]
                    assert (
                        sum(route["two_signs_two_move_bits"].values())
                        == bank["daughter_outcomes"][6 + receipt["address"]]
                    )
                    for k, row in route["flight_at_both_arrived"].items():
                        assert sum(row.values()) == route["two_signs_two_move_bits"][k]
                    assert receipt["coarrivals"] == sum(
                        sum(row.values())
                        for row in route["flight_at_both_arrived"].values()
                    )
