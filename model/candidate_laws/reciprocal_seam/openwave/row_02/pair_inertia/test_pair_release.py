"""Independent identities for the released plane and localized position readers."""
import math
import copy
import gzip
import json
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia import release as r


class PairRelease(unittest.TestCase):
    def test_equal_phase_impulse_has_different_work_for_matched_packets(self):
        for n in r.LENGTHS:
            overlap = (2+math.cos(math.tau/n))/3
            for pulse in r.PULSES:
                angle = 2*pulse*math.tau/n
                for q in (1, 2):
                    _, energy, variance, packet_energy = r.distribution(n,q,pulse)
                    if q==1:
                        expected = 1-overlap*math.cos(angle)
                        self.assertAlmostEqual(energy,1-math.cos(angle))
                        self.assertAlmostEqual(variance,0)
                    else:
                        expected = 1
                        self.assertAlmostEqual(energy,1)
                        self.assertAlmostEqual(variance,math.sin(angle/2)**2)
                    for bank in packet_energy:
                        self.assertAlmostEqual(float(np.sum(bank)),expected)

    def test_transport_reverses_and_dephasing_erases_spatial_first_harmonic(self):
        for n in r.LENGTHS:
            for q in (1, 2):
                words, index, _, reader, _ = r.bench(n,q)
                center = q-1
                mirror = [index[tuple(sorted((center-x)%n for x in word))] for word in words]
                plus = r.distribution(n,q,1)[0]
                minus = r.distribution(n,q,-1)[0]
                for a,b in zip(plus,minus,strict=True):
                    np.testing.assert_allclose(a[mirror], b, atol=1e-12, rtol=0)
                self.assertGreater((1 if q==1 else -1)*float(plus[2]@reader),0.05)
                self.assertAlmostEqual(float(plus[-1]@reader),0)
                self.assertGreater(float(np.abs(plus[2]-plus[-1]).sum()),0.2)

    def test_spectral_filter_hides_the_positive_work_tail(self):
        for n in r.LENGTHS:
            for pulse in (1,2):
                w = r.work_law(n,pulse)
                self.assertLess(w["lowest_band_work"], 0)
                self.assertGreater(w["higher_energy_probability"], 0.04)
                self.assertAlmostEqual(w["lower_weighted_work"] + w["higher_weighted_work"], 0)
                self.assertEqual(w["unchanged_energy_probability"], 0)
            self.assertEqual(r.work_law(n,0)["unchanged_energy_probability"], 1)

    def test_complete_record(self):
        result = r.result()
        self.assertTrue(r.matches(r.HERE/"release.json", result))
        for key,row in result["by_length_charge_abs_pulse"].items():
            n,q,s = map(int,key.split("/"))
            self.assertEqual(row["final_resolved_in_predicted_direction"],6)
            self.assertEqual(row["dephased_resolved"],0)
            for intervals in row["pooled_work_intervals"].values():
                for lo,hi in intervals.values():
                    if q == 1:
                        self.assertGreater(lo,0)
                    else:
                        self.assertLessEqual(lo,0)
                        self.assertGreaterEqual(hi,0)
                if q == 2:
                    work = result["two_measurement_pair_work"][f"{n}/{s}"]["lowest_band_work"]
                    self.assertLess(work, intervals["plane"][0])

    def test_stronger_kick_populates_two_distinct_lower_energies(self):
        n, pulse = 18, 2
        words, index, h, _, _ = r.bench(n, 2)
        plane = np.zeros(len(words), dtype=complex)
        for j in range(n):
            sites = tuple(sorted((j, (j+1) % n)))
            local_kick = np.exp(1j*math.tau*pulse*sum(sites)/n)
            plane[index[sites]] = (-1)**j * local_kick / math.sqrt(n)

        # Use the complete occupation-word Hamiltonian. Its degenerate
        # eigenvectors may mix opposite translation phases on a real basis.
        energies, vectors = np.linalg.eigh(h.toarray())
        weights = abs(vectors.T @ plane)**2
        law = r.work_law(n, pulse)
        lower = energies < 1-1e-10
        lowest = np.isclose(energies, 1 + law["lowest_band_work"], atol=1e-8, rtol=0)
        other = lower & ~lowest
        supported = energies[lower & (weights > 1e-10)]
        self.assertEqual(len(np.unique(np.round(supported, 10))), 2)
        self.assertAlmostEqual(weights[lower].sum(), law["lower_energy_probability"])
        self.assertAlmostEqual(weights[other].sum(), 0.085438, places=6)
        self.assertAlmostEqual(weights[lower] @ (energies[lower]-1), law["lower_weighted_work"])

    def test_normalized_dephased_packet_does_not_pass_for_a_coherent_release(self):
        data = json.loads(gzip.decompress((r.HERE/"release-counts.json.gz").read_bytes()))
        row = copy.deepcopy(next(a for a in data["trials"] if a["q"]==2 and a["pulse"]==1))
        row["words"][-1] = row["mixture"]
        with self.assertRaisesRegex(ValueError, "joint position distribution"):
            r.pointer_readout(row)

    def test_chernoff_limits_with_no_clicks_and_kick_calibration(self):
        low,high = r.pooled_energy(0,4,30)
        self.assertEqual(low,0)
        self.assertLess(high,0.001)
        low,high = r.pooled_energy(4*r.SHOTS,4,30)
        self.assertLess(low,1)
        self.assertGreater(high,1)
