"""Predict the measured omission residual by time since emission and distance."""

from itertools import combinations
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import norm

from ...unison.round_screen.geometry import chart
from . import early, drive

HERE = drive.HERE
ALPHA = 0.01 / 42
DAYS = np.arange(1, 65, dtype=float)
RULES = ("time", "steps", "arc", "chord", "steps_free", "arc_free", "chord_free")
SEEDS = ("717002", "818010", "919006", "1020040")


def distances(source, addresses):
    geometry, _, _, edge = source
    screen = chart(geometry["faces"])
    ends, lower, corner = addresses[:3]
    assert np.array_equal(screen.edges, ends)
    centers = screen.xyz[ends].sum(1)
    centers /= np.linalg.norm(centers, axis=1, keepdims=True)
    ans = []
    for points, graph in ((centers, lower), (screen.xyz, corner)):
        arc = np.arccos(np.clip(points @ centers[edge], -1, 1))
        chord = np.linalg.norm(points - centers[edge], axis=1)
        assert np.allclose(2 * np.sin(arc / 2), chord, rtol=0, atol=3e-8)
        ans.append(dict(time=0 * arc, steps=graph / 10.0, arc=arc, chord=chord))
    ans[0]["arc"][edge] = 0
    return ans


def panel(root, key):
    expected = json.loads((HERE / "early.json").read_bytes())["histories"][key]
    source, row, ad, y = early.read(root, 0)
    assert (
        row["manifest"] == expected["manifest"]
        and row["current"] == expected["current"]
    )
    source2, row2, _, y2 = early.read(root, 1279)
    assert row2 == row

    def omit(src, second):
        t = row["label"]
        f = drive.driven(src[2], src[3], "omit", t)
        return drive.forecasts(src, second, t, t + 64, drives={"omit": f})["omit"]

    p, q = omit(source, False), omit(source2, True)
    proof = []
    data = []
    for i, d in enumerate(distances(source, ad)):
        np.testing.assert_array_equal(y[i], y2[i])
        diff = float(np.linalg.norm((p[i] - q[i]).ravel()) / np.sqrt(3))
        if not diff < 0.1:
            raise ValueError("unstable omission forecast")
        delta = (y[i] - p[i]).reshape(64, -1)
        proof.append(
            dict(
                gap=diff,
                readings=delta.size,
                target=sha256(
                    np.ascontiguousarray(y[i], dtype="<f8").tobytes()
                ).hexdigest(),
            )
        )
        data.append(
            ({k: v if i == 0 else np.repeat(v, 4) for k, v in d.items()}, delta)
        )
    return data, proof


def aggregate(samples, key):
    distances = np.concatenate([r[key] for r, _ in samples])
    observed = np.hstack([a * a - 3 for _, a in samples])
    _, idx = np.unique(np.rint(distances * 200).astype(int), return_inverse=True)
    count = np.bincount(idx)
    d = np.bincount(idx, weights=distances) / count
    signal = np.asarray([np.bincount(idx, weights=y) for y in observed]) / count
    return d, signal, count


def curve(distance, theta):
    amp, offset, slope, width, eta = theta
    t = DAYS[:, None]
    return amp * expit(
        (t + eta * t * t / 128 - offset - slope * distance[None, :]) / width
    )


def loss(theta, d, signal, count):
    amp, offset, slope, width, eta = theta
    t = DAYS[:, None]
    a = (t + eta * t * t / 128 - offset - slope * d[None, :]) / width
    z = expit(a)
    err = amp * z - signal
    u = err * count[None, :] / count.sum()
    k = u * amp * z * (1 - z) / width
    grad = np.array(
        [
            (u * z).sum(),
            -k.sum(),
            -(k * d).sum(),
            -(k * a).sum(),
            (k * (t * t / 128)).sum(),
        ]
    )
    return float((u * err).sum() / 2), grad


def learn(samples, rule):
    key = rule.split("_")[0]
    opt = rule.endswith("_free")
    inputs = aggregate(samples, key)
    limits = [
        (0, 25),
        (0, 64),
        (0, 100 if key != "time" else 0),
        (0.25, 32),
        (-0.95, 1) if opt else (0, 0),
    ]
    starts = [(2, 16, 18, 3, 0), (1, 24, 15, 6, 0), (2, 12, 12, 4, 0), (1, 35, 0, 6, 0)]
    if opt:
        starts.extend([(1, 12, 8, 2, -0.5), (3, 18, 24, 6, 0.6)])
    best = None
    for start in starts:
        solution = minimize(
            loss,
            start,
            jac=True,
            args=inputs,
            method="L-BFGS-B",
            bounds=limits,
            options=dict(maxiter=700, ftol=1e-13, gtol=1e-9),
        )
        if solution.success and (best is None or solution.fun < best.fun):
            best = solution
    if best is None:
        raise ValueError("no converged fit")
    return best.x.tolist()


def distinguish(a, b, delta):
    w = a - b
    m = np.max(np.abs(w))
    radius = np.linalg.norm((w * delta).ravel()) + np.sqrt(3) * m * norm.isf(ALPHA / 2)
    v = 18 * np.sum(w * w) + 12 * radius**2
    t = np.log(4 / ALPHA)
    width = 2 * (np.sqrt(2 * v * t) + 6 * m * t)
    gap = np.sum(w * (2 * (delta**2 - 3) - a - b))
    return dict(
        gap=float(gap / delta.size),
        width=float(width / delta.size),
        result=int(np.sign(gap)) if abs(gap) > width else 0,
    )


def compare(train, target):
    params = {name: learn(train, name) for name in RULES}
    d, delta = target
    predicted = {k: curve(d[k.split("_")[0]], v) for k, v in params.items()}
    risk = {k: float(np.mean((delta**2 - 3 - a) ** 2)) for k, a in predicted.items()}
    tests = [
        dict(a=a, b=b, **distinguish(predicted[a], predicted[b], delta))
        for a, b in combinations(RULES, 2)
    ]
    return dict(fits=params, loss=risk, tests=tests)


def run(*roots):
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(2) as workers:
        panels, checks = zip(*workers.map(panel, roots, SEEDS), strict=True)
    if len(roots) != len(SEEDS):
        raise ValueError("need all four surveys")
    out = dict(
        plan=sha256((HERE / "FRONT_PLAN.md").read_bytes()).hexdigest(),
        alpha=ALPHA,
        checks=dict(zip(SEEDS, checks, strict=True)),
    )
    for i, m in enumerate(("electric", "loop")):
        out[m] = compare([d[i] for d in panels[:3]], panels[-1][i])
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
