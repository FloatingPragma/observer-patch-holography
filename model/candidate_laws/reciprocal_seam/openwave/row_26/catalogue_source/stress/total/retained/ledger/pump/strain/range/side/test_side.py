"""Check the full tangent space and all outside electric and magnetic means."""

import json

import numpy as np
from sympy import cancel, Matrix, diag, ones

from . import read as r


def test_archive():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_tangent():
    # Seven aggregated directions span all 16 individual electric gains
    # and the three magnetic coefficients. Include independent end changes.
    t = r.t
    for i in range(8):
        a, d, b, f, c, u, w, v = (1 + t * int(i == j) for j in range(8))
        k = 5 * b + 5 * f + 4 * c
        matrix = diag(1 / u, 1 / v, 1 / w) * Matrix(
            [[5 * b + a, -a, 0], [-a, a + d + 4 * c, -d], [0, -d, 5 * f + d]]
        )
        # Side values can change with a gain. Use arbitrary derivatives.
        h, j = 1 + 2 * t, 2 - 3 * t
        y2 = matrix * ones(3, 1) * h / 9
        y3 = 2 * y2 - matrix * (y2 - ones(3, 1) * j) / 9
        z = r.recover([None, r.AVG * y2, r.AVG * y3], [h, j])
        estimated = r.absolute(z, k)
        targets = ((a + d) / 2, (b + f) / 2, c, (u + w) / 2, v)
        for got, actual in zip(estimated, targets, strict=True):
            diff = cancel(got - actual)
            assert diff.subs(t, 0) == diff.diff(t).subs(t, 0) == 0
        ticket = (matrix[0, 0] / u + matrix[2, 2] / w) / (1 / u + 1 / w)
        diff = cancel(ticket - z[0, 0])
        assert diff.subs(t, 0) == diff.diff(t).subs(t, 0) == 0


def test_exterior_means():
    _, C, A = r.base.pump.chart()
    c = np.array(C, float)
    inside = np.any(c[:, r.FACES], axis=1)
    exterior = np.ones(c.shape[1], bool)
    exterior[list(r.FACES)] = False
    rng = np.random.default_rng(3401)
    drives = rng.normal(size=(24, c.shape[0]))
    drives[:, inside] = 0
    results = []
    for trial in json.loads((r.HERE / "readings.json").read_bytes())["probes"].values():
        g, mag = r.gains(C, A, list(map(r.Q, trial["gains"])))
        g = np.array(g, float).ravel()
        mag = np.array(mag, float).ravel()
        e = np.zeros(c.shape[0])
        b = np.zeros(c.shape[1])
        observations = []
        for u in drives:
            e += u
            b -= mag * (c.T @ (g * e)) / 3
            new = e + c @ b / 3
            paid = (c[:, 2] * (e + new) * g)[inside].sum() * b[2] / 108
            e = new
            observations.append(np.r_[e[~inside], b[exterior], paid])
        results.append(observations)
    for item in results[1:]:
        np.testing.assert_allclose(item, results[0], rtol=0, atol=1e-12)
