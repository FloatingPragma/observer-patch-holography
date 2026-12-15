"""Check the full neutral projector, detector and price pullback."""

import json
from math import pi, sqrt

import numpy as np

from . import neutral_survival as n

DATA = json.loads(n.OUT.read_bytes())


def test_stored_comparisons():
    replay = n.run()
    # All tabulated rates are to the nearest billionth.
    assert replay == DATA
    for side in "NP":
        c = replay[side]["controls"]
        m = replay[side]["neutral"]
        for key in ("equal", "reversed"):
            r = c[key]
            assert r["gap"] == n.s.UNIT
            prices = [(e + pi / 2 * sum(odd)) / n.s.UNIT for e, *odd in r["visits"]]
            np.testing.assert_allclose(
                prices, np.array(r["prices"]) / n.s.UNIT, atol=5e-9, rtol=0
            )
        assert not any(c["equal"]["odd"])
        assert abs(np.mean(c["reversed"]["odd"]) / n.s.UNIT - 4 / m**2) < 1e-9
        if side == "P":
            assert abs(np.mean(c["early"]["odd"]) / n.s.UNIT - 1 / 3) < 1e-9


def test_sector_and_worst_miss():
    rng = np.random.default_rng(730)
    for side, count in [("N", 158), ("P", 24)]:
        g, f = n.s.p.f.panel(side)
        u, v, m = n.split(g)
        assert v.shape == (12600, count)
        # Compress the actual gap analyser. Each five-colour-coordinate
        # block resolves into the certain space and scores at most 1−1/m.
        a = u.T @ f[:, :1440]
        b = u.T @ v
        np.testing.assert_allclose((b.T @ b).toarray(), np.eye(count), atol=1e-11)
        detector = (a @ a.T - b @ b.T).tocoo()
        assert np.all(detector.row // 5 == detector.col // 5)
        blocks = np.zeros((u.shape[1] // 5, 5, 5))
        np.add.at(
            blocks,
            (detector.row // 5, detector.row % 5, detector.col % 5),
            detector.data,
        )
        spec = np.linalg.eigvalsh(blocks)
        assert spec.min() >= -1e-11 and abs(spec.max() - (1 - 1 / m)) < 1e-11
        for layer in n.s.p.f.LAYERS:
            y = g.generator(layer) @ u
            assert np.linalg.norm((y - u @ (u.T @ y)).data) < 1e-10
        z = rng.normal(size=12600) + 1j * rng.normal(size=12600)
        z /= np.linalg.norm(z)
        assert (
            abs((m - 1) * np.mean(n.odd(g, z)) - np.linalg.norm(z - u @ (u.T @ z)) ** 2)
            < 1e-11
        )


def test_cross_term_and_margins():
    for side, low, exact in [("N", 1.010, 1.001), ("P", 1.272, 1.306)]:
        g, _ = n.s.p.f.panel(side)
        _, v, m = n.split(g)
        for start in range(4):
            h, q = n.matrices(g, v, start)
            # Build the pullback directly from each individual free prefix.
            y = v
            z = 0 * v
            prefix = []
            for i, layer in enumerate(n.s.p.layers(start)):
                t = g.generator(layer) @ y
                for unitary in reversed(prefix):
                    t = unitary.conj().T @ t
                z = z + n.s.WEIGHTS[(i + start) % 4] * t / 10
                prefix.append(g.layer(layer))
                y = prefix[-1] @ y
            np.testing.assert_allclose(h, (v.T @ z).toarray(), atol=1e-11)
            np.testing.assert_allclose(
                q, (z.conj().T @ z).toarray() - h @ h, atol=1e-11
            )
        for limit, e, outside in [(low, 0.001, 0.001 * (m - 1)), (exact, 0.005, 0)]:
            miss = m * (sqrt(e) + sqrt(outside)) ** 2 + outside
            assert (
                n.FLOOR[side] * (1 - miss) - 2 * n.CROSS * sqrt(miss) - 0.00012 - 1e-8
                > limit
            )
