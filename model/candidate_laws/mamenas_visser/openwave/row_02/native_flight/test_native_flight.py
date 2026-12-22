"""Check the sector reduction from separate tensor-amplitude and graph calculations."""

from itertools import product

import numpy as np

from model.experiments.mamenas_visser_formation.reference import operators
from model.candidate_laws.mamenas_visser.openwave.row_02.native_flight import (
    __main__ as flight,
)


def test_full_label_law_entangled_with_reference():
    # A joint superposition across both sectors and unequal sector amplitudes
    # on a disjoint spectator, including phases that differ by measurement.
    rng = np.random.default_rng(7321)
    joint = rng.normal(size=(6, 6, 3)) + 1j * rng.normal(size=(6, 6, 3))
    joint += np.eye(6)[:, :, None]
    joint /= np.linalg.norm(joint)
    loc = np.arange(6) // 3
    for arm, eta in flight.VISIBILITY.items():
        rate = flight.move_rate(arm)
        for sign_phase in (-1, 1):
            psi = joint * np.exp(1j * sign_phase * 1.19 * loc)[:, None, None]
            incoming = np.array(
                [
                    [
                        np.linalg.norm(psi[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]) ** 2
                        for j in (0, 1)
                    ]
                    for i in (0, 1)
                ]
            )
            empirical = np.zeros((2, 2))
            for sign in (-1, 1):
                # Construct each branch on amplitudes without the matrix reduction.
                sym = (psi + psi.transpose(1, 0, 2)) / 2
                anti = (psi - psi.transpose(1, 0, 2)) / 2
                tested = (
                    np.sqrt((1 + sign * eta) / 2) * sym
                    + np.sqrt((1 - sign * eta) / 2) * anti
                )
                ks = operators(0, 7, int(sign < 0))
                for i, j in product((0, 1), repeat=2):
                    v = np.einsum("pa,qb,abr->pqr", ks[i], ks[j], tested)
                    empirical[i, j] += np.linalg.norm(v) ** 2
            np.testing.assert_allclose(
                empirical, (1 - rate) * incoming + rate * incoming.T, rtol=0, atol=2e-14
            )


def test_single_marker_harmonics_and_adjacent_pair():
    # Independent five-fold cell adjacency and a direct one-step count.
    graph = np.zeros((12, 12))
    for a, b in flight.EDGES:
        graph[a, b] = graph[b, a] = 1
    kernel = np.eye(12) - (5 * np.eye(12) - graph) / 60
    eig = np.linalg.eigvalsh(kernel)
    np.testing.assert_allclose(
        eig,
        sorted(
            [1]
            + [(55 + np.sqrt(5)) / 60] * 3
            + [0.9] * 5
            + [(55 - np.sqrt(5)) / 60] * 3
        ),
    )
    start = flight.mask((1, 9))
    swaps = flight.transpositions()
    step = flight.readings(flight.exact_law(start, 1, 0.5, swaps), start)
    assert np.isclose(step["adjacent"], 14 / 15)
    assert np.isclose(step["same_word"], 13 / 15)
    for site in range(12):
        p = flight.exact_law(1 << site, 12, 0.5, swaps)
        np.testing.assert_allclose(
            p[1 << np.arange(12)], np.linalg.matrix_power(kernel, 12)[:, site]
        )


def test_phase_order_and_intervening_which_site():
    excerpt, optical, *_ = flight.loaded_source()
    for arm, eta in flight.VISIBILITY.items():
        for direction, inside in product((-1, 1), (False, True)):
            angle = direction * np.pi / 3
            p = flight.fringe(excerpt, optical["contrast"], angle, inside, arm).reshape(
                2, 2, 4
            )
            ideal = 0.5 if inside else (1 - eta * np.sin(angle)) / 2
            assert np.isclose(p[:, 0, :].sum(), ideal)
            assert np.isclose(p[:, :, 2].sum(), 0.5)
            np.testing.assert_allclose(p.sum(axis=(1, 2)), [0.5, 0.5])


def test_pair_work_changes_at_fixed_single_work_and_measured_word():
    from model.candidate_laws.mamenas_visser.openwave.row_02.native_flight import (
        separated_work,
    )

    calibration = separated_work.sector_work()
    assert calibration["max_commutator_with_total_material"] < 3e-14
    assert calibration["reference_plus_pair_quarter_anchor_keV"] == [0, 511, 1149.75]
    excerpt, optical, *_ = flight.loaded_source()
    for port in flight.mass.PORTS:
        word, raw, frame, *_ = flight.source(excerpt, port, optical["contrast"])
        obs = separated_work.same_sector(raw, frame, word)
        assert np.isclose(
            obs["two_source_principal"], 2 * obs["one_source_principal_and_lifted"]
        )
        assert np.isclose(
            obs["two_source_lifted"] - obs["two_source_principal"],
            obs["analytic_pair_difference"],
        )
        assert obs["analytic_pair_difference"] > 0
        assert obs["max_phase_change_per_completed_word"] < 1e-13
        assert obs["max_energy_change_under_exchange_of_any_source_or_store"] < 1e-13
