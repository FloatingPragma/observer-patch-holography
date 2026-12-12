"""Direct incidence solves and signed c3 steps, independent of the Gram recursion."""

import json
import unittest

import numpy as np

from . import compare as a

c = a.c


def energy(e, b, f):
    # Returns the Gram matrix on ten basis pulses, in raw-field units.
    cross = (e @ f.c) @ (b / f.area).T
    return e @ e.T + (b / f.area) @ b.T - (cross + cross.T) / 6


def step(e, b, f):
    b = b - e @ f.c / 3
    return e + (b / f.area) @ f.c.T / 3, b


def direct(path, f, weights, D):
    Y = np.eye(80)[list(path[1:])] - np.eye(80)[list(path[:-1])]
    B = np.linalg.pinv(D)
    G = Y @ B.T
    kick = np.zeros((10, len(f.edges)))
    for i, (x, y) in enumerate(zip(path, path[1:])):
        k = f.edges.index(tuple(sorted([x, y])))
        kick[i, k] = 1 if x > y else -1
    np.testing.assert_allclose(kick @ D.T, Y, atol=1e-12)
    E = kick - G
    # After independent waits only individual pulse squares survive.
    trip = 2 * np.diag(np.sum(E * E, axis=1))
    out = np.zeros_like(kick)
    flux = np.zeros((10, len(f.area)))
    for i in range(9, -1, -1):
        out[i] += kick[i]
        if i:
            out, flux = step(out, flux, f)
    np.testing.assert_allclose(out @ D.T, Y, atol=1e-12)
    fixed = np.zeros((10, 10))
    for t in weights:
        out, flux = step(out, flux, f)
        rev, back = out.copy(), flux.copy()
        for i in range(10):
            rev[i] -= kick[i]
            rev, back = step(rev, back, f)
        np.testing.assert_allclose(rev @ D.T, 0, atol=1e-12)
        fixed += t * energy(rev, back, f)
    return np.stack([G @ G.T, trip, fixed]) / 18


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f, _ = c.launch.complete()
        cls.D = np.zeros((80, len(cls.f.edges)))
        for j, (x, y) in enumerate(cls.f.edges):
            cls.D[x, j], cls.D[y, j] = 1, -1
        w = a.schedule(*a.chart(cls.f))
        cls.weights = np.array([u / sum(w) for u in w])
        cls.receipt = json.loads((a.HERE / "result.json").read_text())

    def test_finite_clock(self):
        E = np.eye(105)
        B = np.zeros((105, 27))
        avg = np.zeros_like(E)
        avg_b = np.zeros_like(B)
        for w in self.weights:
            E, B = step(E, B, self.f)
            avg += w * E
            avg_b += w * B
        np.testing.assert_allclose(avg, np.linalg.pinv(self.D) @ self.D, atol=1e-12)
        np.testing.assert_allclose(avg_b, 0, atol=1e-12)
        self.assertGreater(abs(E - avg).max(), 0.01)

    def test_targets(self):
        for name, path in [("original", a.EXAMPLE), ("contrast", a.PRIMARY)]:
            meters = direct(path, self.f, self.weights, self.D)
            for data in self.receipt["comparisons"]:
                w = np.array(list(map(float, c.weight(data["duty_x2"]).values())))

                def average(p):
                    q = c.records(p)[:, :10]
                    return np.array([w @ ((q @ M) * q).sum(axis=1) for M in meters])

                delta = average(0) - average(1)
                expected = [
                    data[name][s] * 1e-9
                    for s in ("gradient_gap", "trip_gap", "fixed_gap")
                ]
                np.testing.assert_allclose(delta, expected, rtol=0, atol=1e-9)
                self.assertGreater(delta[1], 0)
                if name == "contrast":
                    self.assertLess(delta[2], 0)

    def test_far_receivers(self):
        # One positive sharp word, one fixed time sequence and three actual returns.
        # Include the complete initial gradient. The final excess must agree.
        path = a.EXAMPLE
        s = np.array([[0.0] * 80 for _ in range(3)])
        s[:, list(path[:-1])] = c.records(1)[0, :10]
        s[np.arange(3), [78, 12, 67]] = -3
        E = s @ np.linalg.pinv(self.D).T
        initial = E.copy()
        B = np.zeros((3, 27))
        for i in [*range(9, -1, -1), *range(10)]:
            x, y = path[i], path[i + 1]
            j = self.f.edges.index(tuple(sorted((x, y))))
            E[:, j] += (s[:, y] - s[:, x]) * (1 if x < y else -1)
            s[:, [x, y]] = s[:, [y, x]]
            for _ in range(1 + (7 * i) % 20):
                E, B = step(E, B, self.f)
            np.testing.assert_allclose(E @ self.D.T, s, atol=1e-12)
        delta = np.diag(energy(E, B, self.f) - initial @ initial.T)
        self.assertGreater(np.ptp(np.diag(initial @ initial.T)), 0.1)
        self.assertGreater(min(delta), 0)
        self.assertLess(np.ptp(delta), 1e-10)

    def test_joint_prices(self):
        # Accumulate terminal swaps directly, independently of the prefix formula.
        for p in (0, 1):
            words = [c.word(k, p)[:10] for k in c.CHOSEN]
            for i, (source, route) in enumerate(
                [(0, list(c.r.routes())[9]), (2, range(9))]
            ):
                w = list(words[source])
                delta = np.array([c.r.Q[t] for t in w]) - np.array(
                    [c.r.Q[t] for t in words[1]]
                )
                applied = np.zeros(9)
                for k in route:
                    w[k], w[k + 1] = w[k + 1], w[k]
                    applied[k] += c.r.Q[w[k]] - c.r.Q[w[k + 1]]
                self.assertEqual([c.r.Q[t] for t in w], [c.r.Q[t] for t in words[1]])
                self.assertEqual(
                    2 * (delta @ delta) + applied @ applied,
                    self.receipt["rank_slide_count_budget"][p][i][1],
                )

    def test_no_missing_paths(self):
        graph = {x: set() for x in range(80)}
        for x, y in self.f.edges:
            graph[x].add(y)
            graph[y].add(x)

        def count(path):
            if len(path) == 11:
                return 1
            return sum(count(path + [k]) for k in graph[path[-1]] if k not in path)

        self.assertEqual(sum(count([i]) for i in graph), self.receipt["directed_paths"])

    def test_record(self):
        self.assertEqual(json.dumps(a.run()), json.dumps(self.receipt))
