"""Check finite-profile separation against independently varied visit durations."""

from fractions import Fraction as R
import json
import numpy as np
from . import finite_threshold as f


def test_receipt_and_resolution():
    data = json.loads(f.OUT.read_bytes())
    assert data == f.run()
    # Total probability lower bound after allowing a non-split component.
    for side, a in [("N", R(351, 100)), ("P", R(340, 100))]:
        ceiling = R(data[side]["low_ceiling"], f.UNIT)
        for floor, prob in [(a, R(19999, 20000)), (R(502, 100), R(199, 200))]:
            z = 27 * (1 - prob)
            r = floor * prob - z - ceiling
            assert r > 0 and r**2 > 4 * z * ceiling
        for row in data[side]["comparisons"]:
            assert 9460 * 10**6 < row["heralded"] < 10090 * 10**6


def test_detector_and_derivative():
    for side in ["N", "P"]:
        g, split = f.panel(side)
        assert abs(split.T @ split - f.eye(3384)).max() < 1e-12
        # Reconstruct the gap decision directly on each of the 2520 layouts.
        v = g.data[0]
        hole = np.argmax(v == 0, axis=1)
        rank = ((np.arange(10) < hole[:, None]) & (v == 1)).sum(1)
        expected = np.where(
            (rank == 3), 1, 5 * ((hole > 0) & (hole < 9) & ((rank == 0) | (rank == 6)))
        )
        assert np.array_equal(
            np.rint(split[:, :1440].power(2).sum(1).A.ravel().reshape(-1, 5).sum(1)),
            expected,
        )
        assert np.array_equal(
            np.rint(split.power(2).sum(1).A.ravel().reshape(-1, 5).sum(1)),
            np.maximum(expected, 1),
        )
        for j in (0, 1, 3, 4):
            assert abs(g.signs[j] @ g.det + g.det).max() < 1e-13

        rng = np.random.default_rng(314)
        y = rng.normal(size=3384) + 1j * rng.normal(size=3384)
        y /= np.linalg.norm(y)
        x = split @ y
        for start in (1, 3):

            def run(t):
                out = x
                for j in range(start, start + 4):
                    out = g.layer(f.LAYERS[j % 4], t) @ out
                return out

            h = 1e-5
            estimate = 1j * np.vdot(run(1), (run(1 + h) - run(1 - h)) / (2 * h))
            predicted = np.vdot(y, f.duration(g, split, start) @ y)
            assert abs(estimate - predicted) < 1e-6


def test_fringe_margin_and_reflection():
    # One probability, including both the finite-step and measurement errors.
    eps = R(27**3, 6 * 512**2) + R(1024, 40000)
    cut = 1024 * (R(50325, 100000) - R(1, 2))
    assert R(3261, 1000) + eps < cut < R(340, 100) - eps
    for side in ("N", "P"):
        g, cols = f.panel(side)
        w, stride, codes, fields = g.data
        ix = codes.searchsorted(w[:, ::-1] @ stride)
        assert np.array_equal(ix[ix], np.arange(len(ix)))
        # Reflect the companion too. Its charge is now beyond holder 9.
        right = fields + 3 * int(side == "P")
        assert np.array_equal(right[ix, :9], -fields[:, 8::-1])
        if side == "P":
            assert not np.array_equal(fields[ix, :9] ** 2, fields[:, 8::-1] ** 2)
        mirrored = f.cuts.c.Positive((w, stride, codes, right))
        r = np.eye(5)
        for j in range(5, 0, -1):
            for s in g.signs[:j]:
                r = s @ r
        assert np.max(abs(r @ r - np.eye(5))) < 1e-13
        assert abs(abs(g.det @ r @ g.det) - 1) < 1e-13
        for j in range(5):
            assert np.max(abs(r @ g.signs[j] - g.signs[4 - j] @ r)) < 1e-13

        def reflect(x):
            return (r @ x.reshape(-1, 5, 3)[ix]).reshape(-1, 3)

        x = cols[:, [0, 735, 3300]].toarray()
        branch = []
        for sign in (1, -1):
            v = reflect(x)
            for layer in f.LAYERS:
                v = mirrored.layer([8 - k for k in layer], 1 + sign / 1024) @ v
            branch.append(v)
        # Direct squared projection onto |+Y> on the two arms.
        hit = np.sum(abs(branch[0] - 1j * branch[1]) ** 2, axis=0) / 4
        np.testing.assert_allclose(hit, f.fringe(g, x, 0), rtol=0, atol=1e-13)
        null = sum(np.sum(abs(v) ** 2, axis=0) for v in branch) / 4
        np.testing.assert_allclose(null, 0.5, rtol=0, atol=1e-13)
