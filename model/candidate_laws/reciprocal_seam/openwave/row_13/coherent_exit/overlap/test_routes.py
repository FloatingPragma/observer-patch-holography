import json
import subprocess
import tempfile
import unittest
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from .pairs import HERE, UNIT, Calendar, cases, compile_check, second
from .routes import PRICES, Meter, adjacency, exact, profile, sharp_words, source


class Overlap(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.g = source()
        cls.m = Meter(cls.g)
        cls.c = Calendar(cls.g, cls.m)

    def test_waits(self):
        """Exercise the Collider on the deposited wiring and compare every seam."""
        path = HERE.parents[7] / "large-defect-collider/docs/LSS/sphere-field.js"
        self.assertEqual(
            sha256(path.read_bytes()).hexdigest(),
            "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e",
        )
        with np.load(HERE.parents[3] / "runs/level1-seed2026120113.npz") as data:
            rows = data["neighbors"].tolist()
        edges = self.c.edges
        # Four signed changes on distinct seams. This tests the response,
        # without assuming that this chosen pulse is within the work budget.
        pulse = tuple(
            (edges.index(e), d)
            for e, d in [((78, 79), -1), ((8, 11), 3), ((9, 37), -1), ((6, 7), -4)]
        )
        obj = dict(
            peers=sum(rows, []),
            back=[rows[b].index(i) for i, row in enumerate(rows) for b in row],
            enrolled=[
                int(self.g.has_edge(i, b)) for i, row in enumerate(rows) for b in row
            ],
            edges=edges,
            pulse=pulse,
        )
        readings = json.loads(
            subprocess.check_output(
                ["node", HERE / "compare.mjs", path], input=json.dumps(obj).encode()
            )
        )
        basis, err = self.c.band(pulse, None)
        for k, row in readings.items():
            for i, x in enumerate(row):
                value = F(x) * UNIT
                mid, coeff = basis[i]
                self.assertLessEqual(abs(value - mid), sum(map(abs, coeff)) + err + 1)
                if int(k) < 2:
                    target = self.c.band(pulse, int(k))[0][i][0]
                    self.assertLessEqual(target, value)
                    self.assertLess(value, target + 1)
        self.assertNotEqual(readings["0"], readings["1"])

    def test_compatibility(self):
        """Check the second matching independently using cliques, including empty."""
        rows = cases(self.g, self.m, self.data["positive"], self.c, (None,))
        # A case containing the probe and several nonzero current alternatives.
        j, cap, key, options = next(
            r for r in rows if r[0] >= 1 and any(any(o[3:]) for o in r[-1])
        )
        # Keep enough edges for overlaps and a light test. The replay uses all.
        options = options[:13]
        compatible = nx.Graph()
        compatible.add_nodes_from(range(len(options)))
        for a, x in enumerate(options):
            for b, y in enumerate(options[:a]):
                if not set(x[:2]) & set(y[:2]):
                    compatible.add_edge(a, b)
        expected = set()
        count = 0
        for selected in [[]] + list(nx.enumerate_all_cliques(compatible)):
            sums = [sum(options[i][k] for i in selected) for k in range(2, 29)]
            if sums[0] - sum(map(abs, sums[1:])) > cap:
                continue
            count += 1
            transport = {
                u: v for i in selected for u, v in (options[i][:2], options[i][1::-1])
            }
            out = [3 * transport.get(x // 3, x // 3) + x % 3 for x in key]
            expected.add(bytes(sorted(out[:9]) + out[9:]))
        with tempfile.TemporaryDirectory() as root:
            program = Path(root) / "match"
            compile_check(program)
            counts, buf = second(
                program,
                [(j, cap, key, options), (80, cap, key, list(reversed(options)))],
            )
        self.assertGreater(count, 1)
        self.assertEqual(counts["admissible_upper"], 2 * count)
        self.assertEqual({buf[i : i + 10] for i in range(0, len(buf), 21)}, expected)
        for i in range(0, len(buf), 21):
            self.assertEqual(
                int.from_bytes(buf[i + 10 : i + 21], "little"), (1 << j) | (1 << 80)
            )

    def test_diagonal(self):
        for preparation in range(2):
            words = list(sharp_words(preparation))
            # Check that the graph really is the product of four 3-vertex graphs.
            graph = adjacency(words)
            codes = list(np.ndindex((3, 3, 3, 3)))
            for j, a in enumerate(codes):
                self.assertEqual(
                    graph[j],
                    tuple(
                        k
                        for k, b in enumerate(codes)
                        if sum(x != y for x, y in zip(a, b)) == 1
                    ),
                )
            self.assertEqual(exact(dict.fromkeys(range(81), 8000), graph), 0)
            with self.assertRaisesRegex(ValueError, "positive certificate"):
                exact(dict.fromkeys(range(81), 7999), graph)
            self.assertEqual(exact(dict.fromkeys(range(0, 81, 3), 6000), graph), 0)
        self.assertEqual(sum(PRICES), 559513)

    def test_profile(self):
        samples = profile(self.g, self.m, self.data["neutral"])
        r = sp.sqrt(2)
        # Check the stopped comparison by direct diagonalization in exact arithmetic.
        H = sp.Matrix([[456, -3, 0], [-3, 432, -3], [0, -3, 456]])
        lam, _, vectors = min(H.eigenvects(), key=lambda row: row[0])
        z = vectors[0]
        probs = [sp.simplify(x**2 / z.dot(z)) for x in z]
        self.assertEqual(sp.simplify(probs[1] - sp.Rational(1, 2) - r / 3), 0)
        groups = sp.Matrix([x["group_totals"] for x in samples["criteria"]])
        means = (groups.T * sp.Matrix(probs)) / 3
        ref = HERE.parents[2] / "row_14/return_threshold/projection.json"
        raw = json.loads(ref.read_bytes())["station"]["neutral"]["continuous"][0][2]
        for x, y in zip(means, raw["groups"], strict=True):
            self.assertLess(abs(float(x) - y), 1e-9)
        self.assertEqual(sp.simplify(sum(probs) / 81 / 108), sp.Rational(1, 8748))
