"""Recheck the angular slope, optical bound and independent continuum predictions."""

from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre
from scipy.stats import norm

from ...unison_loom import relativity
from . import angular, negative, impulse, sky


def saved(n):
    return json.loads((Path(__file__).parent / f"{n}.json").read_bytes())


def sample():
    job = next(j for j in negative.sample() if j[1] == "L2-826093")
    _, info, tape = impulse.source.extract(job)
    return job[1], info, tape


def test_incidence():
    key, info, tape = sample()
    first = saved("angular")["cases"][key]
    model = relativity.instrument(info)
    C, V, k, P = [model[n] for n in ("C", "V", "k", "P")]
    V, k, P = V[:, :8], k[:8], P[:, :8]
    M = np.sum(abs(C), axis=0) / 6
    faces, F, w, basis, meta = angular.chart(2)
    np.testing.assert_allclose(F @ F.T, (V @ V.T) * np.sqrt(M[:, None] * M), atol=1e-12)
    measured = tape["rate"][:, :, 0] * 2 / 15 + tape["rate"][:, :, 2] * 3 / 10
    vals = []
    for value in measured[:8]:
        # Take the Hessian in the link directions before compressing.
        gram = (P.T @ C) @ np.diag(value / M) @ (C.T @ P)
        a, b = np.diag(gram)[:3].mean(), np.diag(gram)[3:].mean()
        vals.append((b - a) / (k[3] ** 2 - k[0] ** 2))
        op = gram / np.outer(k, k)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(op), np.linalg.eigvalsh((F.T * value) @ F), atol=1e-11
        )
    np.testing.assert_allclose(first["first"], vals, atol=1e-11)
    np.testing.assert_allclose(np.sum(basis, 0), 0, atol=1e-10)
    np.testing.assert_allclose(meta["se"], np.linalg.norm(w) * np.sqrt(97 / 300))
    assert meta["weight_min"] > 0
    for level in (2, 3):
        a = angular.chart(level)
        assert a[-1]["shape"] == 35
        np.testing.assert_allclose(a[2].sum(), 1)
        assert a[2].min() > 0


def test_window_and_inequality():
    raw = saved("angular")
    for name, items in raw["panels"].items():
        cases = [r for k, r in raw["cases"].items() if k.startswith(name)]
        assert angular.summary(cases) == {
            k: r for k, r in items.items() if k != "chart"
        }
        sigma = items["chart"]["se"]
        cap = items["chart"]["cap"] / items["chart"]["r0"] ** 2
        for row in cases:
            for z in row["contrast"]:
                a, c = z["a"], z["c"]
                theta = (3 - a) / (c - a)
                scale = np.exp(cap * (3 - a) * (c - 3))
                vec = np.zeros(len(row["first"]))
                vec[2] = 1
                vec[a - 1] = -(1 - theta) * scale
                vec[c - 1] = -theta * scale
                np.testing.assert_allclose(
                    z["curved"],
                    vec @ row["first"]
                    + norm.ppf(raw["alpha"]) * sigma * np.linalg.norm(vec),
                    atol=1e-12,
                )
                # Saturate the semiconvexity inequality with a quadratic
                # log radius having equal endpoint values.
                logratio = quad(lambda t: cap * (t - (a + c) / 2), a, 3)[0]
                np.testing.assert_allclose(np.exp(-2 * logratio), scale)
                assert np.dot(vec, np.full_like(vec, 0.5)) <= 0
        assert sum(r["blank"] for r in items["panel"].values()) == 0


def test_harmonic_alignment():
    # Check the cubature with different nodes and the addition formula.
    t, w = np.polynomial.legendre.leggauss(12)
    Y = sky.grid(t, (np.arange(25) + 0.3) * 2 * np.pi / 25)
    for j in range(5):
        b = Y[:, j * j : (j + 1) ** 2]
        plane = Y[:, 1:4] @ Y[4, 1:4] / 3
        np.testing.assert_allclose(
            b @ b[4], (2 * j + 1) * eval_legendre(j, plane), atol=1e-11
        )
    y = Y[:, 1:9]
    check = np.einsum("ni,nj,nk,n->ijk", y, y, Y, np.repeat(w / 50, 25))
    np.testing.assert_allclose(check.reshape(64, 25), sky.continuous(), atol=1e-11)
    for level in (2, 3):
        for discrete in (True, False):
            U, D, fit, v, _ = sky.calibration(level, discrete)
            np.testing.assert_allclose(U.T @ U, np.eye(36), atol=1e-11)
            np.testing.assert_allclose(fit @ D, np.eye(25), atol=1e-11)
            np.testing.assert_allclose(U.T @ np.ones(len(U)), D[:, 0], atol=1e-10)
            assert np.linalg.matrix_rank(np.eye(36) - D @ fit, tol=1e-10) == 11


def test_holdout():
    key, info, tape = sample()
    for name in ("sky", "sampling"):
        data = saved(name)["cases"][key]
        discrete = name == "sampling"
        fresh = sky.read(info, tape, discrete)
        for w, rows in data.items():
            for split, z in rows.items():
                if z is None:
                    continue
                for n, val in z.items():
                    np.testing.assert_allclose(fresh[w][split][n], val, atol=1e-7)
        amended = tape["rate"].copy()
        amended[2:8:2, :, 0] += 4
        obs = sky.read(info, {"rate": amended}, discrete)["2-8"]["parity"]
        original = fresh["2-8"]["parity"]
        np.testing.assert_array_equal(obs["coeff"], original["coeff"])
        assert obs["fit"] > original["fit"] + 25
        np.testing.assert_allclose(obs["log"], original["log"], atol=1e-8)
