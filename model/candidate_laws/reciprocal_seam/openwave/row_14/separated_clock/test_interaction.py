"""Independent field and colour checks for both orientations of one split."""

from itertools import permutations
import json
import unittest

import numpy as np

from . import interaction as study
from . import compare as c


class Interaction(unittest.TestCase):
    def test_colour(self):
        # Build each separated determinant by permuting a three-colour basis.
        perms = list(permutations(range(3)))
        signs = {p: round(np.linalg.det(np.eye(3)[list(p)])) for p in perms}
        source = {}
        for missing in perms:
            for order in np.ndindex(2, 2, 2):
                # The cyclic order on the other two colours is positive.
                flat = tuple(
                    1 + (a + 1 + (b ^ t)) % 3
                    for a, t in zip(missing, order)
                    for b in range(2)
                )
                source[flat] = signs[missing] * (-1) ** sum(order)
        self.assertEqual(len(source), 48)
        computed = study.colour()
        for cut in study.CUTS:
            dot = 0
            for a in perms:
                for b in perms:
                    w = np.zeros(6, int)
                    w[list(cut)] = np.array(a) + 1
                    w[list(study.complement(cut))] = np.array(b) + 1
                    dot += signs[a] * signs[b] * source.get(tuple(w), 0)
            self.assertEqual(dot**2, 48 * 36 * computed[cut])

    def test_pulses(self):
        f, _ = c.launch.complete()
        D = np.zeros((80, len(f.edges)))
        for k, (x, y) in enumerate(f.edges):
            D[x, k] = 1
            D[y, k] = -1
        m = np.linalg.pinv(D)
        table = json.loads((c.HERE / "interaction.json").read_bytes())
        for result in table["measurements"]:
            w = c.weight(result["duty_x2"])
            prob = np.array([float(w[k]) for k in c.KEYS])
            for p in (0, 1):
                charges = c.records(p)
                field = charges @ m[:, list(c.PATH) + [c.PROBE]].T
                for idx in [0, -1]:
                    a = np.zeros((len(charges), 80))
                    for i, q in enumerate(charges):
                        selected = np.flatnonzero(q == 1)
                        for j in selected[:3] if idx == 0 else selected[3:]:
                            a[i, c.PATH[j]] = 1
                        a[i, c.PROBE if p else c.PATH[np.flatnonzero(q == -3)[1]]] = -3
                    E = a @ m.T
                    mutual = prob @ np.sum(E * (field - E), axis=1) / 9
                    lo, hi = result["cuts"][idx]["mixed_N_P_x1e9"][p]
                    self.assertTrue(lo < 1e9 * mutual < hi)
