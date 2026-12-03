"""Independent complete-word checks of the local source and clock measurements."""
from itertools import combinations
import unittest

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import clock_experiment as experiment
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import clocks
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import paired_clocks
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe.clock_sources import RECEIPT, phase_rate
from tools.strict_json import load


def two_home_words(aperture, source, probe):
    # All internal seams and every enrolled link incident on the two homes.
    # Include the true partner of every such link to register any escaping tag.
    owners = (source, probe)
    frames = aperture["frames"]
    edges = [((x,a),(x,b)) for x in owners for a,b in experiment.EDGES]
    for x, a, y, b, vote, other in aperture["links"]:
        if vote and other and (x in owners or y in owners):
            edges.append(((x,frames[str(x)][a]), (y,frames[str(y)][b])))
    sites = sorted({site for edge in edges for site in edge})
    words = list(combinations(sites, 2))
    index = {word:i for i,word in enumerate(words)}
    row, col, values = [], [], []
    for left,right in edges:
        for spectator in sites:
            if spectator in (left,right):
                continue
            i = index[tuple(sorted((left,spectator)))]
            j = index[tuple(sorted((right,spectator)))]
            row.extend((i,j,i,j))
            col.extend((i,j,j,i))
            values.extend((.5,.5,-.5,-.5))
    return words, index, coo_matrix((values,(row,col)), shape=(len(words),)*2).tocsr()


class ClockExperiment(unittest.TestCase):
    def test_paired_hands_measure_differential_motion_at_matched_appointments(self):
        shots = 1_000_000
        # Both observers experience the same irregular, source-dependent phase drift.
        # Independent constant offsets at each detector and preparation also cancel.
        def bank(angles):
            x, y = .2*np.cos(angles), .2*np.sin(angles)
            return np.rint(shots*np.column_stack((.5+x, .5-x, .5+y, .5-y, np.full(len(x), .5)))).astype(int)

        lo = np.array([.2, 2., -2.7, 1.1])
        hi = np.array([1.3, -2.9, -.1, 2.4])
        paired = np.array([[bank(lo), bank(hi)], [bank(lo+.7), bank(hi-1.1)]])
        lower, upper = paired_clocks.excursion(paired, shots, .0001)
        self.assertEqual(lower, 0)
        self.assertLess(upper, .01)
        altered = hi.copy()
        altered[2] += np.pi/2
        paired[0, 1] = bank(altered)
        bounds = paired_clocks.excursion(paired, shots, .0001)
        self.assertLessEqual(bounds[0], np.pi/2)
        self.assertGreaterEqual(bounds[1], np.pi/2)
        self.assertGreater(bounds[0], 1.55)
        self.assertEqual(paired_clocks.excursion(paired[:, :, [0, 3, 1, 2]], shots, .0001), bounds)

    def test_paired_hand_receipt_and_source_independent_controls(self):
        records = paired_clocks.result()
        self.assertTrue(clocks.matches(clocks.HERE/"paired-clocks.json", records))
        self.assertEqual(records["source_stations_resolving_a_change"],
                         {"exchange": 0, "positive": 38, "negative": 38, "scalar": 0})

    def test_all_remote_product_energies_under_actual_two_tag_swaps(self):
        aperture = load(RECEIPT)
        frames = aperture["frames"]
        for s, probes in experiment.stations(aperture):
            for _, p in probes:
                words, index, h = two_home_words(aperture,s,p)
                indices = np.array([[index[tuple(sorted(((s,i),(p,j))))] for j in range(12)]
                                    for i in range(12)])
                columns = []
                for f in experiment.modes(tuple(frames[str(s)])):
                    for g in experiment.modes(tuple(frames[str(p)])):
                        v = np.zeros(len(words))
                        v[indices] = np.outer(f,g)
                        columns.append(v)
                matrix = np.stack(columns,axis=1)
                levels = np.add.outer(experiment.LEVELS,experiment.LEVELS).ravel()
                np.testing.assert_allclose(h@matrix, matrix*levels, atol=1e-13, rtol=0)
                if (s,p) == (67108866,67108867):
                    evolved = expm_multiply(-1.25j*h,(columns[0]+1j*columns[1])/np.sqrt(2))
                    at_port = [i for i,w in enumerate(words) if (p,4) in w]
                    expected = .125+np.sqrt(5)/20*np.sin(1.25*np.sqrt(5))
                    self.assertAlmostEqual(float(np.sum(abs(evolved[at_port])**2)),expected)

    def test_source_response_separates_energy_and_common_shifts(self):
        summary = clocks.verify(reacquire=True)
        for record in [summary["common_gain"], *(x["gain_intervals"] for x in summary["by_source"])]:
            for name, gain in (("exchange",0),("scalar",0),("positive",.125),("negative",-.125)):
                lo, hi = record[name]
                self.assertLessEqual(lo, gain)
                self.assertGreaterEqual(hi, gain)
                if gain:
                    self.assertGreater(lo*hi, 0)
        self.assertEqual(len(summary["by_source"]),38)

    def test_clock_reader_rejects_lost_visibility_and_aliases(self):
        with self.assertRaisesRegex(ValueError, "visibility"):
            phase_rate(np.full((6,5), 50), 100, .01, .25, 8)
        bank = np.tile([900,100,500,500,500],(5,1))
        with self.assertRaisesRegex(ValueError, "winding"):
            phase_rate(bank, 1000, .01, 1, 8)

    def test_supports_and_gaps_are_instrument_readings(self):
        aperture = load(RECEIPT)
        s, probes = next(experiment.stations(aperture))
        self.assertEqual((s,probes),(67108866,((1,67108867),(9,67108913))))
        for x in (s,probes[0][1],probes[1][1]):
            f = experiment.modes(tuple(aperture["frames"][str(x)]))
            np.testing.assert_allclose(f@f.T,np.eye(2),atol=1e-13,rtol=0)
            self.assertAlmostEqual(np.prod(f[:,4]),np.sqrt(5)/20)
            np.testing.assert_allclose(f[:,aperture["frames"][str(x)]],0,atol=1e-13)

    def test_intermediate_phase_slip_and_dephased_counter_are_retained(self):
        with np.load(clocks.COUNTS, allow_pickle=False) as archive:
            original = archive["clock"][0,0,0,0]
        bank = original.copy()
        bank[25] = bank[25,[3,2,0,1,4]]
        with self.assertRaisesRegex(ValueError, "common clock frequency"):
            phase_rate(bank, experiment.SHOTS, .006, .25, 8)
        bank = original.copy()
        bank[:,4] = 0
        with self.assertRaisesRegex(ValueError, "Dephased clock"):
            phase_rate(bank, experiment.SHOTS, .006, .25, 8)
