"""Independent exclusion-walk replay of the current-resolved balanced guide."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_08 import balanced_collision as bench


def test_independent_exclusion_graph_predicts_the_complete_receiver():
    # Coordinates are four unordered lowers. An unlike adjacent pair has a
    # single move across its boundary and a diagonal half-unit.
    placements = list(map(frozenset, combinations(range(8), 4)))
    pos = {p: i for i, p in enumerate(placements)}
    h = lil_matrix((len(pos), len(pos)))
    for i, sites in enumerate(placements):
        for left in range(7):
            right = left + 1
            if (left in sites) != (right in sites):
                h[i, i] += 0.5
                h[i, pos[sites ^ {left, right}]] -= 0.5
    h = h.tocsr()

    def two_pairs(a, b):
        return np.array([((a[0] in s) - (a[1] in s)) * ((b[0] in s) - (b[1] in s))
                         for s in placements]) / np.sqrt(24)

    source = two_pairs((0, 1), (6, 7))
    receiver = two_pairs((0, 1), (2, 3))
    opposite = two_pairs((4, 5), (6, 7))
    report = json.loads(bench.RECEIPT.read_bytes())
    for row in report["reads"]:
        if row["gateway"] != "open":
            continue
        state = expm_multiply(-1j * row["exposure"] * h, source)
        p = row["probability_both_pairs_odd_at_left"]
        np.testing.assert_allclose([abs(receiver @ state)**2, abs(opposite @ state)**2], p, atol=1e-10)
        assert abs(state.sum()) < 2e-12
    eig, modes = np.linalg.eigh(h.toarray())
    excited = eig[np.abs(modes.T @ source) > 1e-7]
    bounds = report["material_spectrum_on_the_open_source"]["line_intervals_in_units_of_one_over_ten_million"]
    assert len(excited) == len(bounds) == 12
    for energy, (lower, upper) in zip(excited, bounds, strict=True):
        assert lower <= energy * 10**7 <= upper


def test_held_gateway_and_reference_controls():
    report = bench.report()
    assert report["charge_changes_from_matched_preselection"] == [[-1, 1], [1, -1]]
    assert report["exact"]["source_energy_mean_exchange_units"] == "5/2"
    assert report["exact"]["random_pair_odd_at_any_exposure"] == "1/4"
    assert report["exact"]["bare_reference_probability_after_discarding_pointers"] == f"1/{comb(8, 4)}"
    assert report["exact"]["single_station_amplitude_moments_in_twice_H"] == ["0", "0", "0", "1/2"]
    for row in report["reads"]:
        clicks = row["counts_by_odd_pair_mask"]
        assert sum(clicks) == row["accepted"]
        assert sum(row["rejections_reference_endpoints_first_odd_second_odd"]) + sum(clicks) == row["issued"]
        if row["gateway"] == "gateway_held" or not row["exposure"]:
            assert not any(c for mask, c in enumerate(clicks) if mask & 3 == 3 or mask & 12 == 12)


def test_joint_endpoint_and_station_charges_for_both_source_orientations():
    # Each set bit denotes one lower of charge -e. Resolve both end pairs and
    # both four-port stations jointly, before averaging any of the four reads.
    masks = (0b00000011, 0b11000000, 0b00001111, 0b11110000)
    charges = [tuple(-(word & mask).bit_count() for mask in masks) for word in bench.WORDS]
    bonds = bench.swaps_and_calibration()
    for reverse, control_ends in ((False, (0, -2)), (True, (-2, 0))):
        source, reported = bench.source(bonds, reverse)
        control = [row[:2] == control_ends for row in charges]
        for weights, (left, right) in ((control, control_ends), (source**2, (-1, -1))):
            mass = Counter()
            for row, weight in zip(charges, weights, strict=True):
                if weight:
                    mass[row] += int(weight)
            probabilities = {row: Fraction(n, mass.total()) for row, n in mass.items()}
            # Two of the four middle ports are lower. Exactly k of those
            # lowers lie in the left station in C(2,k)^2 of the six placements.
            assert probabilities == {
                (left, right, left - k, right - (2 - k)): Fraction(comb(2, k)**2, 6)
                for k in range(3)
            }
        assert reported == [-1 - charge for charge in control_ends]


def test_seeded_counters_agree_across_eigensolvers(monkeypatch):
    bonds = bench.swaps_and_calibration()
    source, _ = bench.source(bonds, False)
    generator, parked, _ = bench.exact_readings(bonds, source)
    expected = json.loads(bench.RECEIPT.read_bytes())["reads"]
    for driver in ("ev", "evd", "evr", "evx"):
        monkeypatch.setattr(bench, "eigh", lambda matrix, d=driver: eigh(matrix, driver=d))
        assert bench.acquisitions(bonds, source, generator, parked) == expected


def test_independent_null_uses_only_the_single_orbital_clock():
    # The exterior-square propagator is the determinant of two independent
    # one-orbital amplitudes. Both source and receiver differences have unit norm.
    incidence = np.diff(np.eye(8), axis=0)
    e, modes = np.linalg.eigh(incidence.T @ incidence / 2)
    source = incidence[[0, 6]] / np.sqrt(2)
    receiver = incidence[[0, 2]] / np.sqrt(2)
    native, independent = json.loads(bench.RECEIPT.read_bytes())["collision_comparison"]
    assert native["amplitude_moments_in_twice_H"][:5] == independent["amplitude_moments_in_twice_H"][:5]
    assert native["amplitude_moments_in_twice_H"][5] != independent["amplitude_moments_in_twice_H"][5]
    for clock, p in independent["single_station_double_odd_probabilities"].items():
        propagator = (modes * np.exp(-1j * int(clock) * e)) @ modes.T
        joint = np.linalg.det(receiver @ propagator @ source.T)
        assert abs(abs(joint)**2 - p) < 1e-10
