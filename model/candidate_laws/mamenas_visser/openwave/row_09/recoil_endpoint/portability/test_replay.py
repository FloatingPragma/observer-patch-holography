"""Independent sampler fixture and physical checks on the signed instruments."""

from itertools import product
from math import comb
import json
from hashlib import sha256
import unittest

import numpy as np

from .. import experiment as exp
from . import replay


class PortabilityTests(unittest.TestCase):
    def test_first_divergent_eight_owner_selection_from_its_raw_pcg_state(self):
        sampler = replay.AcquisitionSampler(929503)
        state = sampler.bit_generator.state
        state["state"]["state"] = 334675681766031373692835880412232065481
        sampler.bit_generator.state = state
        # Every hot source either moved or stayed. The seven spectators may move
        # independently, so these probabilities need no stored probability vector.
        probabilities = [comb(7, j) / 256 for _ in range(2) for j in range(8)]
        expected = [73, 456, 1382, 2182, 2243, 1359, 497, 88,
                    65, 437, 1379, 2235, 2211, 1323, 461, 65]
        np.testing.assert_array_equal(sampler.multinomial(16456, probabilities), expected)
        self.assertEqual(sampler.bit_generator.state["state"]["state"],
                         253898846063765837801280305471842341139)

    def test_zero_mass_consumes_no_uniform_and_keeps_the_following_draw(self):
        seed = 241203
        a = replay.AcquisitionSampler(seed)
        b = replay.AcquisitionSampler(seed)
        a.multinomial(0, [0, 1])
        a.multinomial(10000, [0, 0, 1])
        self.assertEqual(a.bit_generator.state, b.bit_generator.state)
        x = a.multinomial(125, [0.25, 0, 0.25, 0.5])
        y = b.multinomial(125, [0.25, 0.25, 0.5])
        self.assertEqual([x[0], x[2], x[3]], list(y))
        self.assertEqual(a.bit_generator.state, b.bit_generator.state)

    def test_cold_false_herald_is_collector_vacuum_from_independent_pair_read(self):
        rays, _, branches, _ = exp.native()
        g, e, f = rays.T
        gg = np.kron(g, g)
        fg = np.kron(f, g)
        # Keep only a donor g/f record. Resolve the collector with the full
        # orthogonal complement to its ground ray, independently of the producer.
        excited = np.eye(6) - np.outer(g, g.conj())
        source_meter = np.kron(np.outer(g, g.conj()), np.eye(6))
        spectator_meter = np.kron(np.outer(f, f.conj()), np.eye(6))
        energy_meter = np.kron(np.eye(6), excited)
        for n in (5, 8):
            p = 0.0
            for tape in product(range(2), repeat=n):
                output = source_meter @ branches[tape[0]] @ gg
                wt = np.linalg.norm(output) ** 2
                self.assertLess(np.linalg.norm(energy_meter @ output), 1e-13)
                for sign in tape[1:]:
                    other = spectator_meter @ branches[sign] @ fg
                    self.assertLess(np.linalg.norm(energy_meter @ other), 1e-13)
                    wt *= np.linalg.norm(other) ** 2
                p += wt
            self.assertAlmostEqual(p, 2.0 ** (1 - n), places=13)
        self.assertAlmostEqual(abs(np.vdot(e, g)), 0., places=13)

    def test_archive_and_retrospective_readouts_still_bind_to_their_bytes(self):
        data = (replay.acquisition.HERE / "results.json").read_bytes()
        self.assertEqual(sha256(data).hexdigest(), replay.RECEIPT)
        r = json.loads(data)
        for loc, target in (("929503", (262508, 32809)), ("929521", (262427, 32539))):
            s = r["labs"][loc]
            for n, count in zip(("5", "8"), target, strict=True):
                banks = s["board"][n]["readouts"]
                self.assertEqual(banks["cold/0"]["donor_census_with_vacuum_collector"], count)
                self.assertEqual(banks["cold/0"]["admitted"], 0)
                for arm, target_rung in (("coherent/0", 1), ("energy_pulse/0", 2)):
                    counts = banks[arm]["joint_donor_index_receiver_index_receiver_rung"]
                    rung = np.asarray(counts).sum(axis=(0, 1))
                    self.assertEqual(rung[target_rung], banks[arm]["admitted"])
                    self.assertEqual(sum(rung), rung[target_rung])
            for sign in (-1, 1):
                for arm, target_bin in (("emitted", 0), ("unit", 3 * sign % 41)):
                    bins = s["five_owner_charge"][arm][str(sign)]["rotor_bins"]
                    self.assertEqual(bins[target_bin], sum(bins))
            self.assertLess(replay.chart.calculate()["labs"][loc]
                            ["upper_m2_in_rung_squared_under_transfer"], -8.77)
