"""Direct moment, harmonic, quintic and count checks for the four-cut reconstruction."""

import json
from fractions import Fraction as F
from itertools import product
from math import asin, cos, exp, sin, sqrt

import numpy as np
from scipy.integrate import quad

from . import four as f
from . import region


def test_profiles():
    ev, od = f.coefficients()
    np.testing.assert_allclose(ev @ f.evals(f.V), np.eye(6), atol=2e-14)
    np.testing.assert_allclose(ev @ np.c_[np.ones(len(f.V)), f.V], 0, atol=1e-14)
    np.testing.assert_allclose(od @ f.V, np.eye(3), atol=1e-14)
    # Compare the whole post-launch sum for general, noisy signed counts.
    v = np.array([0.5, 0.5, 0.0])
    row = 6 * f.evals(v[None]) @ ev + 27 / sqrt(1 - 1 / 64) * (v @ od)
    direct = region.area_integral(v, 1 / 8, f.V, f.W, f.panel.visit(f.V, f.W))
    np.testing.assert_allclose(row[0], direct, atol=3e-11, rtol=0)


def test_tomography():
    settings = f.panel.settings()
    mats, decoder, ranks = f.design(settings)
    assert ranks == [[6, 10], [9, 16], [10, 19], [10, 20]]
    # Fit arbitrary indefinite symmetric data, including trace and cross terms.
    b = np.arange(16).reshape(4, 4) ** 2
    b = b + b.T - np.diag([5, 71, 83, 17])
    ambient = [b[i, j] for i, j in f.S4]
    full = []
    for j, gate in enumerate(settings):
        n = np.array(gate.normal, float)
        L = np.vstack([n[1:], np.eye(3) + np.outer(n[1:], n[1:]) / (1 + n[0])])
        y = f.V @ L.T
        h = np.trace(L.T @ b @ L) / 6 - np.sum(y * (y @ b), axis=1)
        fit = f.coefficients()[0] @ h
        np.testing.assert_allclose(mats[j] @ ambient, fit, atol=8e-13)
        full.append(fit)
    np.testing.assert_allclose(
        decoder @ np.concatenate([full[j] for j in f.FIT]), ambient, atol=1e-12
    )
    # An explicit odd cubic survives the first three cuts.
    for j in f.FIT:
        t, x, y, _ = f.embedding(settings[j].normal) @ np.array([1, 2, 3], dtype=object)
        assert (t * (5 * t - 3 * x) * (5 * t - 3 * y) == 0) == (j != 5)


def test_control_by_volume_and_rim():
    # The quintic needs a fifth-order angular rule. Axes plus cube vertices suffice.
    v = np.array([0.5, 0.5, 0])
    s = sqrt(1 - v @ v)
    c = np.r_[v, s]
    basis = np.c_[np.eye(3) - np.outer(v, v) / (1 + s), -v]
    dirs = np.vstack(
        [np.eye(3), -np.eye(3), np.array(list(product([1, -1], repeat=3))) / sqrt(3)]
    )
    weights = np.repeat([1 / 15, 3 / 40], [6, 8])

    def mean(angle):
        u = cos(angle) * c + sin(angle) * dirs @ basis
        x, y, z, h = u.T
        t = 4 * (x - y) / 7
        # Invert the spatial boost into ambient coordinates.
        return weights @ (
            -h
            * t
            * (5 * t - 3 * (x + t / 4))
            * (5 * t - 3 * (y - t / 4))
            * (5 * t - 3 * z)
            / 256
        )

    a = asin(1 / 8)
    bulk = quad(lambda t: sin(t) ** 2 * mean(t), 0, a)[0]
    delta = 3 * cos(a) * bulk / sin(a) - sin(a) ** 2 * mean(a)
    shift = 30 * delta / (s * cos(a) * sin(a) ** 4)
    assert abs(shift - float(F(126705, 1075648))) < 1e-12


def test_replay():
    record = json.loads((f.HERE / "four.json").read_text())
    f.experiment.replay(f.run(), record)
    for name, u in [("ray", [0.6, 0.8, 0]), ("mixture", [0, 0, 0])]:
        row = record[name]
        p = np.r_[1, u]
        b = np.outer(p, p)
        t = b - (p @ np.diag([-1, 1, 1, 1]) @ p) * np.diag([-1, 1, 1, 1])
        for key, target in [("ambient_B", b), ("normal_tensor_at_origin", t)]:
            for (i, j), (val, err) in zip(f.S4, row[key], strict=True):
                assert abs(val - target[i, j]) < err
        obs, width = row["ball_read_minus_forecast"]
        assert abs(obs) < width < abs(obs - float(F(record["quintic_ball_shift"])))
        assert max(t[1] for t in row["nulls_count_max_fraction"].values()) < 0.3
    assert 2 * 1200 * exp(-f.TAIL) < 3e-10
