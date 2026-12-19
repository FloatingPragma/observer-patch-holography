"""Fit a smooth sky on one set of reports and reserve the other set for prediction."""

from functools import lru_cache
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import sph_harm_y
from scipy.stats import chi2, norm

from ...unison.round_screen.geometry import chart as round_chart
from . import angular, negative, impulse

ALPHA = 0.01 / (12 * 4 * 2 * 16)
CUT = float(-np.log(ALPHA))


def harmonics(theta, phi):
    # Real basis, orthonormal for angular measure divided by 4 pi.
    result = []
    for lnum in range(5):
        for m in range(lnum + 1):
            v = sph_harm_y(lnum, m, theta, phi)
            if m:
                result.extend([np.sqrt(2) * v.real, np.sqrt(2) * v.imag])
            else:
                result.append(v.real)
    return np.stack(result, axis=-1) * np.sqrt(4 * np.pi)


def grid(z, phi):
    t, p = np.meshgrid(np.arccos(z), phi, indexing="ij")
    return harmonics(t.ravel(), p.ravel())


@lru_cache(maxsize=1)
def continuous():
    z, w = leggauss(6)
    Y = grid(z, np.arange(13) * 2 * np.pi / 13)
    w = np.repeat(w / 26, 13)
    np.testing.assert_allclose((Y.T * w) @ Y, np.eye(25), atol=1e-12)
    q = Y[:, 1:9]
    return ((q[:, :, None] * q[:, None, :]).reshape(len(q), 64).T * w) @ Y


@lru_cache(maxsize=1)
def net():
    n = 96
    return grid(
        np.cos(np.arange(n + 1) * np.pi / n), np.arange(2 * n) * np.pi / n
    ), np.pi / n


def positive(coef):
    Y, step = net()
    L = sum(
        np.sqrt(j * (j + 1) * (2 * j + 1) / 2)
        * np.linalg.norm(coef[j * j : (j + 1) ** 2])
        for j in range(1, 5)
    )
    values = Y @ coef
    return float(values.min() - step * L - 1.0e-10), float(
        values.max() + step * L + 1.0e-10
    )


@lru_cache(maxsize=4)
def calibration(level, sampled=False):
    faces, F, _, _, _ = angular.chart(level)
    xyz = round_chart(faces).xyz
    Y = harmonics(
        np.arccos(np.clip(xyz[:, 2], -1, 1)), np.arctan2(xyz[:, 1], xyz[:, 0])
    )
    weight = np.bincount(faces.ravel()) / 6
    aligned = np.empty_like(F)
    for a, b in [(0, 3), (3, 8)]:
        target = Y[:, a + 1 : b + 1] * np.sqrt(weight[:, None])
        u, _, vt = np.linalg.svd(F[:, a:b].T @ target)
        aligned[:, a:b] = F[:, a:b] @ u @ vt
    products = (aligned[:, :, None] * aligned[:, None, :]).reshape(len(F), 64)
    # Only symmetric entries. The 36 nonzero singular directions whiten all
    # observable matrix errors, including the off-diagonal correlations.
    U, d, Vt = np.linalg.svd(products, full_matrices=False)
    assert d[35] > 1e-9 and d[36] < 1e-11
    white = Vt[:36] / d[:36, None]
    design = U[:, :36].T @ Y if sampled else white @ continuous()
    basis, sv, vr = np.linalg.svd(design, full_matrices=False)
    assert sv[-1] > 1e-7
    fit = (vr.T / sv) @ basis.T
    identity = design[:, 0] / np.linalg.norm(design[:, 0])
    np.testing.assert_allclose(design @ fit @ identity, identity, atol=1e-9)
    return (
        U[:, :36],
        design,
        fit,
        identity,
        dict(condition=float(d[0] / d[35]), fit_condition=float(sv[0] / sv[-1])),
    )


def project(x, identity):
    return x - identity * (x @ identity)


def score(cal, a, b):
    _, D, inverse, identity, _ = cal
    if len(a) == 0 or len(b) == 0:
        return None
    z = a.mean(0)
    hold = b.mean(0)
    coeff = inverse @ z
    forecast = D @ coeff
    wanted = project(forecast, identity)
    residual = hold - D @ (inverse @ hold)
    var = angular.VAR / len(b)
    delta = D @ (inverse @ hold) - forecast
    Q = residual @ residual / var + delta @ delta / (var + angular.VAR / len(a))
    log = (wanted @ hold - 0.5 * (wanted @ wanted)) / var
    sigma = (
        float(wanted @ hold / np.sqrt(var * (wanted @ wanted)))
        if wanted @ wanted > 0
        else 0.0
    )
    # Test as issued, even if the training fit is noisy.
    raw = (forecast - hold) @ (forecast - hold) / var
    return dict(
        train=len(a),
        test=len(b),
        coeff=coeff.tolist(),
        bounds=positive(coeff),
        log=float(log),
        direction=sigma,
        fit=float(raw),
        common=float(Q),
        outside=float(residual @ residual / var),
        blank=float(project(hold, identity) @ project(hold, identity) / var),
    )


def read(info, tape, sampled=False):
    cal = calibration(info["level"], sampled)
    np.testing.assert_array_equal(angular.chart(info["level"])[0], info["faces"])
    K = tape["rate"][:, :, 0] * (2 / 15) + tape["rate"][:, :, 2] * 0.3
    x = K @ cal[0]
    labels = np.arange(1, len(x) + 1)
    results = {}
    for name, (lo, hi) in angular.BINS.items():
        index = np.flatnonzero((labels >= lo) & (labels <= (hi or len(x))))
        even = (labels[index] % 2) == 0
        mid = len(index) // 2
        results[name] = dict(
            parity=score(cal, x[index[even]], x[index[~even]]),
            forward=score(cal, x[index[:mid]], x[index[mid:]]),
        )
    return results


def run(large):
    data = {}
    for job in list(negative.sample()) + [
        ("L3", key, large, None) for key in negative.larger.KEYS
    ]:
        _, info, tape = impulse.source.extract(job)
        data[job[1]] = read(info, tape)
    return dict(
        alpha=ALPHA,
        threshold=CUT,
        z=float(norm.isf(ALPHA)),
        critical={str(n): float(chi2.isf(ALPHA, n)) for n in (11, 35, 36)},
        calibration={str(n): calibration(n)[-1] for n in (2, 3)},
        cases=data,
    )


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    (impulse.HERE / "sky.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
