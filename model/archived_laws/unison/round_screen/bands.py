"""Frequencies of a received impulse and quiet power from disjoint active records."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from .. import covariance
from . import latitude, receive
from .geometry import chart

H = 1 / 3
S = H
WIDTH = 16
PREFIX = 32
SPEED = np.sqrt(1.5)
CELL = np.sqrt(3) / 2
RUNS = (1801, 1802, 1803, 1804, 2804, 3804)
SHELLS = 5
N = SHELLS**2


def modes(surface):
    edges = surface.edges
    edge = np.zeros((len(edges), len(surface.area)))
    i = np.arange(len(edges))
    edge[i, edges[:, 0]] = 1
    edge[i, edges[:, 1]] = -1
    edge *= np.sqrt(surface.weight[:, None] / surface.area[None, :])
    pin = SPEED / (2 * surface.radius)
    B = np.vstack((edge, pin * np.eye(len(surface.area))))
    k, V = np.linalg.eigh(B.T @ B)
    if not (k[0] > 0 and k[-1] * H**2 < 4):
        raise ValueError("unstable pass")
    return k, V, B


def project(log, tape, surface, system):
    k, v, B = system
    k, v = k[:N], v[:, :N]
    gradient = B @ v
    unit = gradient / np.sqrt(k)
    lo, mid, hi, impulse = np.moveaxis(tape["rate"], -1, 0)
    first = np.column_stack(((tape["lo"] + tape["hi"]) / 2, lo))
    final = np.column_stack((tape["close"], hi))
    flux = receive.loads(log, tape)
    forced = flux @ gradient[: len(surface.edges)] + impulse @ v
    return k, first @ unit, mid @ v, final @ unit, forced, impulse @ v


def groups():
    return [slice(i * i, (i + 1) ** 2) for i in range(SHELLS)]


def tone(signal):
    # Half-step cosine, with freely fitted amplitude. No proposed spectrum.
    time = np.arange(64) + 0.5

    def error(w):
        x = np.cos(w * time)
        a = (signal[:64] @ x) / (x @ x)
        return float(np.sum((a * x - signal[:64]) ** 2))

    grid = np.linspace(0, np.pi - 1e-5, 2049)
    i = np.argmin([error(w) for w in grid])
    if i == 0 or i == len(grid) - 1:
        raise ValueError("frequency unresolved")
    w = minimize_scalar(
        error,
        bounds=(grid[i - 1], grid[i + 1]),
        method="bounded",
        options={"xatol": 1e-12},
    ).x
    x = np.cos(w * time)
    a = (signal[:64] @ x) / (x @ x)
    held = np.cos(w * (np.arange(64, len(signal)) + 0.5)) * a
    target = signal[64:]
    return float(w), float(np.linalg.norm(held - target) / np.linalg.norm(target))


def assess(seed):
    log, tape, pair = receive.both(seed)
    surface = chart(log["faces"])
    system = modes(surface)
    obs = dict(
        seed=seed,
        receipts=pair,
        radius=float(surface.radius),
        duration=log["passes"],
        kmin=float(system[0][0]),
        kmax=float(system[0][-1]),
        strict=log["strict_repairs"],
    )
    if log["level"] < 3:
        return obs
    k, y, p, z, d, launch = project(log, tape, surface, system)
    factor = surface.radius / (H * SPEED)
    observed = []
    for group in groups():
        ray = launch[0, group]
        if np.linalg.norm(ray) < 1:
            raise ValueError("unexcited")
        r = p[:, group] @ ray / (ray @ ray)
        freq, miss = tone(r)
        observed.append(dict(frequency=freq * factor, held_relative_rms=miss))
    starts = np.arange(PREFIX, len(p) - WIDTH + 1, WIDTH)
    args = k, y, p, z, d, starts, H
    x0, p0, a, b, _ = covariance._prefix(*args, S)
    res = covariance._residual(*args, x0, p0, 1, width=WIDTH)
    W, noise, w, _ = covariance._instrument(k, H, S, width=WIDTH)
    axes = np.einsum("kij,bkj->bki", W, res)
    Q = np.sum(axes**2, axis=2) - np.trace(noise, axis1=1, axis2=2)
    expected = a * w + b / w
    gain = 4 * np.pi * surface.radius * SPEED / (CELL * surface.area.sum()) / (4 * w)

    def powers(values):
        return np.stack(
            [((1 + values[:, g]) * gain[g]).sum(axis=1) for g in groups()], axis=1
        )

    obs.update(
        mode_k=k.tolist(),
        tones=observed,
        starts=(starts + 1).tolist(),
        powers=powers(Q).tolist(),
        finite=powers(expected).tolist(),
        unordered=powers(Q - 1).tolist(),
    )
    return obs


def evaluate(rows):
    large = [r for r in rows if "powers" in r]
    freq = np.mean([[t["frequency"] for t in r["tones"]] for r in large], axis=0)
    X = np.concatenate([r["powers"] for r in large])
    report = latitude.compare(X, freq)
    deleted = [latitude.compare(np.delete(X, i, axis=0), freq) for i in range(len(X))]
    errors = {
        k: (np.std([v[k] for v in deleted], axis=0) * np.sqrt(len(X) - 1)).tolist()
        for k in report
    }
    return dict(
        inputs=rows,
        frequencies=freq.tolist(),
        blocks=len(X),
        powers=X.mean(axis=0).tolist(),
        power_se=(X.std(axis=0, ddof=1) / np.sqrt(len(X))).tolist(),
        read=report,
        se=errors,
        **{
            key: latitude.compare(np.concatenate([r[key] for r in large]), freq)
            for key in ("finite", "unordered")
        },
    )


def run():
    return evaluate([assess(seed) for seed in RUNS])


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    for key in ["blocks", "frequencies", "powers", "power_se"]:
        print(key, r[key])
    for name in ["read", "se", "finite", "unordered"]:
        for key in ["delta", "depth"]:
            print(name, key, np.round(r[name][key], 3))
