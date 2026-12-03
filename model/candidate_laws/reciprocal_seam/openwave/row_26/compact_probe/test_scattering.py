"""Independent instruments for the exterior number meter and the two-stock propagator."""

from itertools import combinations
import json
import unittest

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import scattering as s
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import scattering_full as full
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe.source import fixtures


def word_hamiltonian(n, edges):
    """Independently apply every port transposition to binary material words."""
    masks = [2**a+2**b for a, b in combinations(range(n), 2)]
    index = {x: j for j, x in enumerate(masks)}
    rows, cols, weights = [], [], []
    for j, mask in enumerate(masks):
        for a, b in edges:
            if bool(mask & (1 << a)) != bool(mask & (1 << b)):
                rows.extend((j, index[mask ^ (1 << a) ^ (1 << b)]))
                cols.extend((j, j))
                weights.extend((.5, -.5))
    return coo_matrix((weights, (rows, cols)), shape=(len(masks), len(masks))).tocsr(), masks, index


class ScatteringTests(unittest.TestCase):
    def test_spectator_rank_and_centered_propagation_against_full_words(self):
        edges = [(0, 1), (0, 3), (2, 4), (1, 2), (1, 4)]
        h, words = s.sector(5, edges, 2)
        direct, _, _ = word_hamiltonian(5, edges)
        np.testing.assert_array_equal(h.toarray(), direct.toarray())
        np.testing.assert_array_equal(s.pair_index(5, *words.T), np.arange(len(words)))
        energy, modes = np.linalg.eigh(direct.toarray())
        start = np.eye(len(words))[:, :2]
        times = (0, 2, 4, 6, 12, 24)
        for t, z in zip(times, full.propagations(h, start, 6, times), strict=True):
            expected = modes @ (np.exp(-1j*t*(energy-6))[:, None]*(modes.T @ start))
            np.testing.assert_allclose(z, expected, rtol=0, atol=1e-12)

    def test_complex_response_reconstruction(self):
        effect = np.array([[.4, .11+.05j], [.11-.05j, .7]])
        values = [(v.conj() @ effect @ v).real for v in s.INPUTS]
        np.testing.assert_allclose(s.measured_effect(values), effect, atol=1e-14)
        # Replacing both interference settings with the incoherent mixture preserves
        # the two basis readings and removes the inferred off-diagonal response.
        values[2:] = [np.mean(values[:2])]*2
        np.testing.assert_allclose(s.measured_effect(values), np.diag(np.diag(effect)), atol=1e-14)

    def test_parked_outer_source_evolves_in_the_explicit_four_cell_domain(self):
        fixture = fixtures()[0]
        edges, launch, _ = s.corridor(fixture)
        edges.extend((36+a, 36+b) for a, b in fixture.internal)
        direct, masks, index = word_hamiltonian(48, edges)
        start = np.zeros((len(masks), 3))
        for p in range(12):
            start[index[(1 << launch) | (1 << p)], :2] = s.center_basis(fixture)[p]
            start[index[(1 << launch) | (1 << (36+p))], 2] = fixture.columns[fixture.outside][p]/2
        records = json.loads((s.HERE/"scattering.json").read_text())["fixtures"][0]["records"]
        exterior_mask = ((1 << 12)-1) << 24
        vacant = [not (mask & exterior_mask) for mask in masks]
        for t in (12, 24):
            evolved = expm_multiply(-1j*t*direct, start)
            shell = evolved[vacant]
            effect = shell[:, :2].conj().T @ shell[:, :2]
            row = next(r for r in records if r["exposure"] == t)
            np.testing.assert_allclose(np.linalg.eigvalsh(effect), row["vacuum_eigenvalues"], atol=6e-9, rtol=0)
            self.assertAlmostEqual(np.linalg.norm(shell[:, 2])**2, row["outside_vacuum"], places=7)

    def test_occupation_meter_separates_sources_and_keeps_custody_failures(self):
        corridor = s.result()
        self.assertTrue(s.matches(s.HERE/"scattering.json", corridor))
        for fixture in corridor["fixtures"]:
            read = {r["exposure"]: r for r in fixture["records"]}
            self.assertGreater(read[12]["all_central_sources_minus_outside_interval"][0], 0.)
            self.assertLess(read[24]["all_central_sources_minus_outside_interval"][1], 0.)
            self.assertGreater(read[24]["source_spread_lower"], .02)
            for name in s.ARMS[:4]:
                zero, returned, orthogonal, double = read[24]["center_counts"][name]
                self.assertEqual(zero, 0)
                self.assertGreater(orthogonal+double, s.RADIUS*s.SHOTS)
                self.assertEqual(returned+orthogonal+double, s.SHOTS)

    def test_complete_graph_records_retain_the_inconclusive_late_read(self):
        data = json.loads((s.HERE/"scattering-full.json").read_text())
        self.assertEqual(len(data["fixtures"]), 6)
        for fixture in data["fixtures"]:
            read = {r["exposure"]: r for r in fixture["records"]}
            self.assertEqual(fixture["two_stock_words"], 152076)
            self.assertEqual(fixture["active_edges"], 1437)
            self.assertGreater(read[12]["all_central_sources_minus_outside_interval"][0], 0.)
            lo, hi = read[24]["all_central_sources_minus_outside_interval"]
            self.assertLessEqual(lo, 0)
            self.assertGreaterEqual(hi, 0)
            self.assertGreater(read[24]["source_spread_lower"], 0.)

    def test_full_graph_phase_returns_agree_with_exact_ramsey_bounds(self):
        waves = json.loads((s.HERE/"scattering-full.json").read_text())["fixtures"]
        phases = json.loads((s.HERE/"enclosure.json").read_text())["readings"]
        for wave, phase in zip(waves, phases, strict=True):
            self.assertEqual((wave["board"], wave["footprint"], wave["launch"]),
                             (phase["board"], phase["footprint"], phase["launch_station_port"]))
            returns = wave["matched_phase_returns"]
            self.assertEqual([row["exposure"] for row in returns], [2, 4, 6])
            for row in returns:
                # Both readers use H_2 - 6I. They share the launch port and compare
                # the central orbital and the ring-three orbital in this order.
                bounds = phase["plus_reading_trillionths_xy_inside_outside_independent"][str(row["exposure"])]
                for amplitudes, brackets in zip(row["center_then_outside"], bounds[:2], strict=True):
                    for component, (lower, upper) in zip(amplitudes, brackets, strict=True):
                        # The stored amplitude has ten decimal places. Changing it
                        # by half a unit moves (1 + component)/2 by 25 trillionths.
                        probability = 500_000_000_000 + 50*round(component*10**10)
                        self.assertLessEqual(lower-25, probability)
                        self.assertLessEqual(probability, upper+25)
