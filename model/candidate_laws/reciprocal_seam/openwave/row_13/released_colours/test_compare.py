"""Independent local projectors, blind permutations and Gauss replay."""

from itertools import combinations, product
import json
import unittest

import numpy as np

from . import compare as c, routes as r

DATA = json.loads((c.HERE / "receipt.json").read_text())


def blocks(indices):
    if not indices:
        yield ()
        return
    for others in combinations(indices[1:], 2):
        piece = (indices[0], *others)
        for suffix in blocks(tuple(j for j in indices if j not in piece)):
            yield (piece, *suffix)


class TestColours(unittest.TestCase):
    def test_blind(self):
        # Enumerate all 280 groupings with charge signs masked.
        labels, _, _, supported, *_ = c.release.contract(0)
        x = np.array(labels)[supported, :9].copy()
        x[x > 3] = 4
        bank = x[:, [4, 0, 7, 2, 8, 5, 1, 6, 3]]
        recovered = c.infer(bank)[0]
        valid = []
        for triplet in combinations(c.RANKS, 3):
            y = bank[:, triplet]
            if np.all((y == 4).sum(axis=1) == 1) and np.all(
                np.diff(np.sort(y), axis=1) > 0
            ):
                valid.append(triplet)
        partitions = list(blocks(c.RANKS))
        self.assertEqual(len(partitions), 280)
        self.assertEqual([a for a in partitions if set(a) <= set(valid)], [recovered])
        self.assertEqual(recovered, ((0, 5, 8), (1, 3, 6), (2, 4, 7)))
        with self.assertRaises(ValueError):
            c.infer(np.vstack((x, bank)))

    def test_six_analysers(self):
        # All 729 outputs by a unitary transform on the tensor.
        levels = np.indices((3,) * 6).reshape(6, -1)
        support = np.logical_and.reduce([levels[k] != levels[k + 1] for k in (0, 2, 4)])
        for i in range(3):
            support &= (levels == i).sum(axis=0) == 2
        self.assertEqual(support.sum(), 48)
        eye = np.eye(729)[:, support].reshape((3,) * 6 + (-1,))
        u = np.fft.fftn(eye, axes=tuple(range(6)), norm="ortho").reshape(729, 48)
        vals = np.linalg.svd(u[support], compute_uv=False)
        self.assertAlmostEqual(vals[0], 1)
        self.assertAlmostEqual(vals[1], 1 / np.sqrt(3))
        self.assertAlmostEqual((abs(u[support]) ** 2).sum() / 48, 16 / 243)
        for p in (0, 1):
            words, _, f, active, *_ = c.release.contract(p)
            state = np.zeros((3,) * 6)
            for k in active:
                s = words[k]
                if s[0] > 3 and s[3] > 3 and s[6] > 3 and f[k, 0]:
                    state[tuple(x - 1 for x in s[:9] if x < 4)] = f[k, 0] / np.sqrt(48)
            self.assertAlmostEqual(np.vdot(state, state), 1)
            for y, pass_rate in ((state, 1), (state.swapaxes(0, 2), 0.5)):
                for z in (y, np.fft.fftn(y, norm="ortho")):
                    self.assertAlmostEqual(
                        np.sum(abs(z.ravel()[support]) ** 2), pass_rate
                    )
            for k in range(1, 4):
                for cut in combinations(range(6), k):
                    x = np.moveaxis(state, cut, range(k)).reshape(3**k, -1)
                    self.assertLessEqual(np.linalg.norm(x, 2) ** 2, 1 / 3 + 1e-12)

    def test_parked_split(self):
        # At each intermediate permutation recover the currents from divergence
        # and the unchanged return. No signed swap updates used.
        for p in (0, 1):
            raw = []
            for i in range(3):
                for weak in product(range(3), repeat=3):
                    q = [1] * 9
                    for j, k in enumerate(weak):
                        q[3 * j + k] = 0 if (j == i) ^ bool(p) else -3
                    raw.append(q)
            for marked, b in product((False, True), [0] if not p else [0, -1, -2]):
                prices = []
                size = 1 + max(len(r.plan(h, marked)) for h in range(10))
                for h in range(10):
                    q = np.c_[
                        np.insert(raw, h, 0, axis=1),
                        np.full(81, -3 * p),
                        np.zeros((81, 7)),
                    ]
                    items = []
                    route = r.plan(h, marked)
                    for k in range(size):
                        y = -np.cumsum(q[:, ::-1], axis=1)[:, ::-1]
                        cycle = (
                            b
                            + 3 * p
                            - np.c_[
                                np.cumsum(q[:, 9:0:-1], axis=1)[:, ::-1], np.zeros(81)
                            ]
                        )
                        items.append(
                            ((cycle**2).sum(axis=1) + (y[:, 10:] ** 2).sum(axis=1)) / 18
                        )
                        if k < len(route):
                            i, j = r.EDGES[route[k]]
                            q[:, [i, j]] = q[:, [j, i]]
                    np.testing.assert_array_equal(q[:, r.occupancy(h, marked)], raw)
                    prices.append(np.array(items).reshape(size, 3, 27))
                bank = np.stack(prices, axis=1)
                for row in DATA["shipments"]:
                    if (row["source"], row["marked"], row["return_thirds"]) != (
                        "NP"[p],
                        marked,
                        b,
                    ):
                        continue
                    h = c.release.app.finite(p, row["duty_x2"], -3 * p)
                    folded = h[:15, :15] + h[:15, 15:][:, ::-1]
                    v = np.linalg.eigh(folded)[1][:, 0] ** 2 / 2
                    weights = np.r_[v, v[::-1]].reshape(10, 3, 1) / 27
                    mean = (weights * bank).sum(axis=(1, 2, 3))
                    over = (weights * (bank.max(axis=0) > bank[0])).sum()
                    for name, value in (
                        ("initial", mean[0]),
                        ("change", mean[-1] - mean[0]),
                        ("max_after_start_minus_launch", max(mean[1:]) - mean[0]),
                        ("some_branch_over", over),
                    ):
                        lo, hi = row[name + "_x1e8"]
                        self.assertTrue(lo <= value * 10**8 <= hi, (name, value, row))

    def test_moving_and_still(self):
        # Direct double-precision propagation as a check on the hand envelopes.
        for case in DATA["monitored"]:
            p = "NP".index(case["group"])
            h = c.release.app.finite(p, case["duty_x2"], -3 * p) / c.release.app.D
            e, V = np.linalg.eigh(h)
            u = np.linalg.eigh(h[:15, :15] + h[:15, 15:][:, ::-1])[1][:, 0]
            u = np.r_[u, u[::-1]] / np.sqrt(2)
            gamma = 2 * case["pulse"] * np.arctan(1 / 20)
            v = u[:, None] * np.exp(
                -1j * gamma * np.repeat(np.arange(10), 3)[:, None] * np.array([1, -1])
            )

            def difference(z):
                probs = (abs(z) ** 2).reshape(10, 3, 2).sum(axis=1)
                return np.cumsum(probs[:-1, 0] - probs[:-1, 1]) / 2

            np.testing.assert_allclose(difference(v), 0)
            for t, low in zip(DATA["moving_hand"], case["all_floor_x1e6"]):
                z = V @ (np.exp(-1j * (e - e[0]) * t)[:, None] * (V.T @ v))
                self.assertGreater(min(difference(z)), low / 1e6 - 2e-4)


if __name__ == "__main__":
    unittest.main()
