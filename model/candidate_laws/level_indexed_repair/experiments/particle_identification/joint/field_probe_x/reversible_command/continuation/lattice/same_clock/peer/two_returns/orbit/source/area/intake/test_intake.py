"""P's one-reading contrasts. All lagged counts use actual later payments."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parents[2]
READER = run_path(str(HERE / "read.py"))
REPLAY = run_path(str(HERE / "verify.py"))["replay"]


def lag_matrix(paths, lag):
    """Raw counts for 11, 13, 31 and 33. Size 2 supplies the origin."""
    pairs = Counter()
    for word, n in paths.items():
        pairs[word[0], word[lag]] += n
    return tuple(pairs[i, j] for i in (1, 3) for j in (1, 3))


def centred(paths, lag):
    size = paths.total()
    p, _, _, q = lag_matrix(paths, 0)
    a, b, c, d = lag_matrix(paths, lag)
    assert b == c
    return size * a - p * p, size * b - p * q, size * d - q * q


def norm(matrix, x, y):
    a, b, c = matrix
    return a * x * x + 2 * b * x * y + c * y * y


class Pooled(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths = Counter()
        cls.later = Counter()
        cls.patterns = Counter()
        cls.interrupted = Counter()
        cls.payments = 0
        for name in ("books", "slow"):
            labs = READER["archive"](
                HERE / (name + ".json.gz"), READER["DIGESTS"][name]
            )
            for lab in labs:
                p = lab["sites"][0]
                chart = {int(k): v for k, v in lab["chart"].items()}
                for key, row in lab["runs"].items():
                    cls.payments += REPLAY(lab, chart, key)
                    groups = bytes.fromhex(row["words"][str(p)]).split(bytes(range(3)))
                    assert all(
                        1 <= len(g) <= 3 and set(g) <= {3, 4, 5} for g in groups[40:72]
                    )
                    w = tuple(map(len, groups))
                    for j in range(40, 48):
                        cls.paths[w[j : j + 9]] += 1
                        cls.later[w[j + 8 : j + 17]] += 1
                    cls.patterns[min(w[i : i + 8] for i in range(40, 48))] += 1
                    if w[40:56] != w[56:72]:
                        cls.interrupted[key[2:]] += 1
                    assert w[40:56] == w[48:64]

    def test_counts(self):
        self.assertEqual(self.payments, 5615711)
        self.assertEqual(self.paths.total(), 2304)
        self.assertEqual(self.paths, self.later)
        self.assertEqual(
            self.paths, Counter({w[::-1]: n for w, n in self.paths.items()})
        )
        self.assertEqual(self.interrupted, {"zero": 32})
        self.assertEqual(lag_matrix(self.paths, 0), (364, 0, 0, 652))
        self.assertEqual(lag_matrix(self.paths, 1), (0, 220, 220, 0))
        self.assertEqual(lag_matrix(self.paths, 2), (0, 144, 144, 152))

    def test_scalar(self):
        v = centred(self.paths, 0)
        neg = tuple(-a for a in centred(self.paths, 2))
        self.assertEqual(v, tuple(16 * z for z in (44135, -14833, 67319)))
        self.assertEqual(neg, tuple(16 * z for z in (8281, -5903, 4681)))
        a, b, c = neg
        d, e, f = v
        scale = 16**2 * 1152
        self.assertEqual(
            (d * f - e**2, a * f + c * d - 2 * b * e, a * c - b**2),
            tuple(z * scale for z in (2388113, 511238, 3401)),
        )

        # Both eigenvalues positive. The smaller lies in this exact bracket.
        def determinant(t):
            return (a - t * d) * (c - t * f) - (b - t * e) ** 2

        self.assertGreater(determinant(Q(6873, 10**6)), 0)
        self.assertLess(determinant(Q(6874, 10**6)), 0)

    def test_diffusion_control(self):
        variance = norm(centred(self.paths, 0), 2, 1)
        r, s = (Q(norm(centred(self.paths, k), 2, 1), variance) for k in (1, 2))
        self.assertEqual((r, s), (Q(855, 20503), -Q(1577, 20503)))
        # Keep with probability r, else resample from the actual marginal.
        self.assertGreater(r, 0)
        self.assertLess(r, 1)
        self.assertGreater(r * r, s)

    def test_any_release_weights(self):
        patterns = {
            "12321323": (76, (2, 2, 2)),
            "12322223": (68, (1, 1, 3)),
            "13222232": (68, (1, 1, 3)),
            "13222223": (76, (2, 0, 2)),
        }
        self.assertEqual(len(self.patterns), 4)
        for w, n in self.patterns.items():
            # The later positions are copies by the direct equality above.
            pairs = Counter(tuple(sorted((a, b))) for a, b in zip(w, w[2:] + w[:2]))
            weights = tuple(pairs[key] for key in ((1, 2), (1, 3), (2, 3)))
            self.assertEqual((n, weights), patterns["".join(map(str, w))])
            # Minimise with each two endpoints fixed one unit apart.
            for k, direct in enumerate(weights):
                a, b = weights[k - 2], weights[k - 1]
                self.assertGreaterEqual(direct + Q(a * b, a + b), 1)
        self.assertEqual(norm((2, 0, 2), Q(1, 2), -Q(1, 2)), 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unittest.main()
