"""Regression tests for the stated factor construction and reversal of an observable."""

import copy
import gzip
import json
import math
from runpy import run_path
from types import SimpleNamespace
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
headline = SimpleNamespace(**run_path(str(HERE / "headline.py")))


def mat(f):
    return [[f(i, j) for j in range(4)] for i in range(4)]


def times(a, b):
    return mat(lambda i, j: sum(a[i][k] * b[k][j] for k in range(4)))


def epsilon(i, j, k):
    if len({i, j, k}) != 3:
        return 0
    return 1 if (j - i) % 3 == 1 else -1


class CollectiveReadout(unittest.TestCase):
    def test_exact_cartesian_basis(self):
        # Algebra in the orthonormal basis I/sqrt(3), j_x/sqrt(2), j_y/sqrt(2), j_z/sqrt(2).
        # These matrices have Gaussian integer entries, with no rounded radicals.
        ident = mat(lambda i, j: int(i == j))
        total, relative = [], []
        for a in range(3):
            total.append(
                mat(lambda i, j: 1j * epsilon(a, j - 1, i - 1) if min(i, j) > 0 else 0)
            )
            relative.append(mat(lambda i, j: int((i, j) in ((a + 1, 0), (0, a + 1)))))
        pauli = [
            [
                mat(lambda i, j: total[a][i][j] + hand * relative[a][i][j])
                for a in range(3)
            ]
            for hand in (1, -1)
        ]
        for hand in pauli:
            for i in range(3):
                for j in range(3):
                    p = times(hand[i], hand[j])
                    if i == j:
                        self.assertEqual(p, ident)
                    else:
                        k = 3 - i - j
                        self.assertEqual(
                            p, mat(lambda a, b: 1j * epsilon(i, j, k) * hand[k][a][b])
                        )
                    self.assertEqual(
                        times(pauli[0][i], pauli[1][j]), times(pauli[1][j], pauli[0][i])
                    )
            # With a relative π pulse U_i = -i σ_i the four-leg commutator gives -I.
            self.assertEqual(
                times(times(hand[0], hand[1]), times(hand[0], hand[1])),
                mat(lambda i, j: -ident[i][j]),
            )
        f = mat(lambda i, j: (1 if i == 0 else -1) * ident[i][j])
        for i in range(3):
            self.assertEqual(times(times(f, pauli[0][i]), f), pauli[1][i])
            self.assertEqual(times(times(f, total[i]), f), total[i])

    def test_native_record_and_phase_freedom(self):
        m, modes = headline.source()
        v = headline.pulse(
            m, headline.CARTESIAN[0], math.pi, 128, headline.A, headline.B, True
        )
        swapped = headline.tab(lambda i, j: v[j][i])
        sharp = [headline.compare(w, 1) for w in (v, swapped)]
        for key in sharp[0]:
            a, b = sharp[0][key], sharp[1][key]
            sign = int(key.split(",")[-1])
            self.assertLess(
                max(abs(a[i][j] - sign * b[i][j]) for i in range(3) for j in range(3)),
                1e-13,
            )
        # Change only the relative phase between the scalar and triplet.
        tr = sum(v[i][i] for i in range(3)) / 3
        phase = complex(0.6, 0.8)
        w = headline.tab(lambda i, j: v[i][j] + (phase - 1) * tr * int(i == j))
        outcomes = [
            headline.endpoint_records(headline.compare(e, 1), modes) for e in (v, w)
        ]

        # The crossed pair alone loses this phase. Fresh replica flags retain information about purity.
        def marginal(rows):
            bins = {}
            for key, p in rows.items():
                word, a, b = key.split("/")
                joint_bin = (word.split(",")[-1], a, b)
                bins[joint_bin] = bins.get(joint_bin, 0) + p
            return bins

        merged = [marginal(o) for o in outcomes]
        self.assertLess(max(abs(merged[0][k] - merged[1][k]) for k in merged[0]), 1e-12)
        self.assertGreater(
            max(abs(outcomes[0][k] - outcomes[1][k]) for k in outcomes[0]), 0.03
        )

    def test_count_preserving_wrong_sign_is_detected(self):
        r = json.loads((HERE / "results.json").read_bytes())
        raw = json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))
        changed = copy.deepcopy(raw)
        bank = changed["650051/fringe/left-128/X"]["outcomes"]
        bank["bright"], bank["dark"] = bank["dark"], bank["bright"]
        with self.assertRaisesRegex(
            ValueError, "outside simultaneous Bernstein bounds"
        ):
            headline.verify(r, changed)


if __name__ == "__main__":
    unittest.main()
