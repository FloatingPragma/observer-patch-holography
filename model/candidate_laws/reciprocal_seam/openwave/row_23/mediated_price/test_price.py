"""Checks of the registered stage, the held prices and an independent density replay."""

import copy
import json
import unittest
import numpy as np

from . import acquire, read


class PriceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads((read.HERE / "records.json").read_bytes())

    def test_signed_gauss_replay(self):
        fresh = json.loads(json.dumps(acquire.acquire(False)))
        for s, t in zip(fresh["runs"], self.r["runs"], strict=True):
            self.assertEqual(s["stage"], t["stage"])
            for a, b in zip(s["banks"], t["banks"], strict=True):
                np.testing.assert_allclose(a["one"], b["one"], atol=1, rtol=0)
                for x, y in zip(a["records"], b["records"], strict=True):
                    for xx, yy in zip(x, y, strict=True):
                        np.testing.assert_allclose(xx, yy, atol=1, rtol=0)
        self.assertEqual(fresh["plan_sha256"], self.r["plan_sha256"])

    def test_price_and_witness(self):
        stats = read.compare(self.r)
        self.assertEqual([s["radius"] for s in stats], [1.5, 2])
        for row in stats:
            free, active, mark, change = row["banks"]
            for passive in (free, mark):
                self.assertLess(passive["max_witness"], 0.98)
                self.assertEqual(passive["max_abs_work"], 0)
            self.assertEqual([active["half_first"], active["one_half_first"]], [4, 7])
            self.assertEqual([change["half_first"], change["one_half_first"]], [5, 10])
            self.assertAlmostEqual(active["samples"]["9"][1], 0.4987474933)
            self.assertGreater(active["samples"]["19"][2], 0.9999)
            self.assertLess(active["samples"]["19"][1], 0.013)
        self.assertAlmostEqual(stats[1]["banks"][1]["samples"]["19"][0], 2.932816813)

    def test_corrupt_prediction_and_cost(self):
        for switch in ("phase", "cash", "geometry"):
            r = copy.deepcopy(self.r)
            x = r["runs"][0]
            v = x["banks"][1]
            if switch == "phase":
                v["one"][1][0].reverse()
            elif switch == "cash":
                counts = v["records"][9][0][0]
                counts[0] += 10**7
                counts[1] -= 10**7
            else:
                x["stage"]["exchange18"][4][1] += 1
            with self.assertRaises(AssertionError):
                read.compare(r)

    def test_full_density(self):
        # Determine couplings from signed transpositions. No absolute flux,
        # preparation phases, path sum or c1 matrix from the producer.
        X = np.array([[0, 1], [1, 0]])
        pauli = {"X": X, "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}
        for case in self.r["runs"]:
            bill = np.asarray(case["stage"]["exchange18"]) / 18
            u = np.array([bill[0, 0], bill[0, 1], bill[0, 2]])
            self.assertTrue(np.array_equal(u[:2], [-2, -5]))
            e = np.array(
                [np.dot([a, b, m], u) + m * (a + b) for a, b, m in self.r["bits"]]
            )
            for bank in case["banks"]:
                mix = np.kron(np.eye(4), (np.eye(2) + 1j * X) / np.sqrt(2))
                if bank["arm"] == "free":
                    mix = np.eye(8)
                initial = np.ones((8, 8)) / 8
                if bank["arm"] == "mark":
                    initial *= np.kron(np.ones((4, 4)), np.eye(2))
                for t, (_, hits) in enumerate(bank["records"]):

                    def evolution(k):
                        return np.diag(np.exp(-3j * e * k / bank["kappa"]))

                    w = evolution(self.r["total"] - t) @ mix @ evolution(t)
                    density = w @ initial @ w.conj().T
                    reduced = np.trace(density.reshape(4, 2, 4, 2), axis1=1, axis2=3)
                    for (p, q), counts in zip(self.r["settings"], hits, strict=True):
                        z = np.trace(reduced @ np.kron(pauli[p], pauli[q]))
                        self.assertLess(abs(z - read.signed(counts)), 1e-10)
                    if (
                        t == 19
                        and bank["kappa"] == 18
                        and case["stage"]["seats"][2][1] == 480
                    ):
                        partial = (
                            reduced.reshape(2, 2, 2, 2)
                            .transpose(0, 3, 2, 1)
                            .reshape(4, 4)
                        )
                        eig = np.linalg.eigvalsh(partial).min()
                        if bank["arm"] == "turn":
                            self.assertAlmostEqual(eig, -0.497330923)
                        else:
                            self.assertGreaterEqual(eig, -1e-12)
