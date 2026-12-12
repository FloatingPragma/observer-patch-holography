"""Independent directed survey, field solve, supply controls and phase replay."""

import json
import unittest

import networkx as nx
import numpy as np

from . import compare as c


class Separated(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f, _ = c.launch.complete()
        cls.graph = nx.Graph(cls.f.edges)
        cls.data = json.loads((c.HERE / "receipt.json").read_bytes())
        cls.V = list(c.PATH) + [c.PROBE]
        D = np.zeros((80, len(cls.f.edges)), int)
        for k, (i, j) in enumerate(cls.f.edges):
            D[i, k] = 1
            D[j, k] = -1
        cls.D = D
        cls.M = np.linalg.pinv(D @ D.T)

    def test_directed_paths(self):
        # Enumerate in full. Score by resistance and independently remove
        # all receiver sites reached in zero or one contact.
        graph = self.graph
        batch = [(v,) for v in range(80)]
        for _ in range(9):
            batch = [(*w, v) for w in batch for v in graph[w[-1]] if v not in w]
        self.assertEqual(len(batch), 12520)
        A = np.array(batch)
        diag = self.M.diagonal()
        R = diag[:, None] + diag[None, :] - 2 * self.M
        near = (nx.to_numpy_array(graph, nodelist=range(80)) + np.eye(80))[A, :].sum(
            axis=1
        ) == 0
        self.assertEqual(near.sum(), 764960)
        for duty, count in [(2, 56), (1, 14)]:
            H = c.r.app.finite(0, duty, 0)
            v = np.linalg.eigh(H[:15, :15] + H[:15, 15:][:, ::-1])[1][:, 0]
            pr = np.repeat(np.r_[v, v[::-1]] ** 2 / 54, 27)
            costs = []
            for p in (0, 1):
                q = c.records(p)
                T = -(q.T * pr) @ q / 36
                aa = (R[A[:, :, None], A[:, None, :]] * T[None, :10, :10]).sum((1, 2))
                costs.append(aa[:, None] + 2 * T[-1, :10] @ R[A, :])
            N, P = costs
            self.assertEqual(((N > P) & near).sum(), count)
            for z in (N + P, np.maximum(N, P)):
                ii, jj = np.where(near & (z < z[near].min() + 1e-11))
                self.assertEqual(
                    set(A[x].tobytes() for x in ii),
                    {np.array(c.PATH).tobytes(), np.array(c.PATH[::-1]).tobytes()},
                )
                self.assertEqual(jj.tolist(), [78, 78])

    def test_phase(self):
        written = c.records(1) - c.records(0)
        gradient = []
        for i in range(2):
            e = c.records(i) @ self.M[self.V, :] @ self.D
            np.testing.assert_allclose(e @ self.f.c, 0, atol=1e-12)
            gradient.append(e)
        out = self.data["transfer"]["clock"]
        for k, want in zip(c.CHOSEN, out["conditional_plus_x1e10"], strict=True):
            index = c.KEYS.index(k)
            n, p = [e[index] for e in gradient]
            path = c.translate(self.graph, k)
            a = np.array([path.get(e, 0) for e in self.f.edges])
            np.testing.assert_array_equal(
                a @ self.D.T, np.eye(80, dtype=int)[self.V].T @ written[index]
            )
            # Compute the displacement in the real curl modes.
            U = self.f.u / np.sqrt(self.f.k)
            beta = (n + a - p) @ U
            damp = (beta**2 / self.f.nu).sum() / 72
            for m, bank in zip((0, 1, 11), want, strict=True):
                z = np.exp(-damp + 1j * m * (p @ p - n @ n) / 108)
                np.testing.assert_allclose(
                    np.array(bank) * 2e-10 - 1, [z.real, z.imag], atol=1.1e-10, rtol=0
                )

    def test_meter(self):
        g, m = c.input_sphere()
        n, p = c.table(m, c.PROBE)
        supply = self.data["transfer"]["battery"]
        d = 18 * m.den
        starts = supply["start_numerators"]
        outputs = set()
        landed = []
        for k in c.KEYS:
            for v in starts:
                s = n[k] + v - p[k]
                self.assertGreater(s, 0)
                self.assertNotIn((k, s), outputs)
                outputs.add((k, s))
                if s == d:
                    landed.append((k, v))
        self.assertEqual(set(k for k, _ in landed), set(c.CHOSEN))
        self.assertEqual(len(landed), 3)
        self.assertEqual(len({v for _, v in landed}), 3)
        self.assertGreater(d - max(starts), 0.0488 * d)
        self.assertEqual(len({s for _, s in outputs} | set(starts) | {0}), 2432)
        # On the one-level output, recording the input price destroys
        # both cross terms but leaves every charge probability unchanged.
        coherent = np.ones((3, 3)) / 3
        copied = coherent * np.eye(3)
        np.testing.assert_array_equal(np.diag(coherent), np.diag(copied))
        self.assertEqual(copied[0, 1] + copied[1, 2], 0)
        self.assertGreater(coherent[0, 1] * coherent[1, 2], 0)

    def test_splits_on_selected_words(self):
        # Compare the colour-weak recombinations with the full P support.
        col = c.r.column(1)

        def count(a, b, transform):
            def chosen(k):
                sample = c.word(k, 1)[:10]
                return {
                    w[: k[0]] + (0,) + w[k[0] :]
                    for w, i in col.items()
                    if i == k[1]
                    and all(
                        (v == 0 or v >= 4) or s < 4
                        for v, s in zip(sample, w[: k[0]] + (0,) + w[k[0] :])
                    )
                }

            left = chosen(a)
            right = chosen(b)
            self.assertEqual(len(left), 48)
            support = {w[:i] + (0,) + w[i:] for w in col for i in (a[0], b[0])}
            hits = 0
            for x in left:
                y = transform(x)
                if y not in right:
                    continue
                for mask in range(1, 512 if a[0] != b[0] else 256):
                    u, v = zip(
                        *(
                            (j, i) if mask >> s & 1 else (i, j)
                            for s, (i, j) in enumerate(zip(x, y))
                        )
                    )
                    if u in support and v in support:
                        break
                else:
                    hits += 1
            return hits

        a, b, z = c.CHOSEN
        self.assertEqual(
            count(a, b, lambda w: tuple(w[i] for i in c.r.PERM) + (0,)), 12
        )
        self.assertEqual(count(z, b, lambda w: w[1:] + (0,)), 24)
