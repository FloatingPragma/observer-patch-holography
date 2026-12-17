"""Conditional exact radiation metric and an independent transverse comparison."""

import argparse
import json
from hashlib import sha256
from math import cos, sin, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..scatter import redistribution as drawn
from ..sky import sky
from . import experiment as e
from . import panel as p

HERE = Path(__file__).parent
ETA = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])
U = np.array([0.6, 0.8, 0.0, 0.0])
Z = np.array([0.0, 0.0, 1.0, 0.0])
S = np.array([0.0, 0.0, 0.0, 1.0])
SEED = 202612171420


def family(t, stretch=1.0):
    freq = sqrt(2) * stretch
    c = cos(freq * t)
    s = sin(freq * t)
    a = (Z + S) / 2 + (Z - S) * c / 2 + U * s / sqrt(2)
    b = freq * (-(Z - S) * s / 2 + U * c / sqrt(2))
    d = freq**2 * (-(Z - S) * c / 2 - U * s / sqrt(2))
    x, y = tan(t), 1 / cos(t)
    return (
        np.r_[x, y * a],
        np.r_[y * y, y * (b + x * a)],
        np.r_[2 * x * y * y, y * (d + 2 * x * b + (1 + 2 * x**2) * a)],
    )


def event(y):
    s = sqrt(1 - y @ ETA[:4, :4] @ y)
    frame = np.vstack([np.eye(4), -ETA[:4, :4] @ y / s])
    return np.r_[y, s], frame


def survey(y, alpha, offset=0.0, stretch=1.0):
    x, basis = event(y)

    def score(t):
        return family(t, stretch)[1] @ x

    t = brentq(score, -0.4, 0.4, xtol=2e-15)
    a, ell, h = family(t, stretch)
    k = sqrt(1 + alpha * alpha) + offset - alpha * (a @ x)
    d = h @ x
    assert k > 0 and d > 0
    g = (basis.T @ ETA @ basis) / (k * k)
    return g, ell @ basis, k, d, t


def numerical(y, alpha, offset=0.0, stretch=1.0, step=0.00016):
    # Direct central derivatives of g and connection. This route uses neither
    # the conformal curvature nor the stationary Hessian formula.
    axis = step * np.eye(4)

    def metric(u):
        return survey(u, alpha, offset, stretch)[0]

    def connection(z):
        dg = np.stack([(metric(z + a) - metric(z - a)) / (2 * step) for a in axis])
        low = (dg.transpose(2, 0, 1) + dg.transpose(2, 1, 0) - dg) / 2
        return np.einsum("ab,bij->aij", np.linalg.inv(metric(z)), low)

    c = connection(y)
    dc = np.stack([(connection(y + a) - connection(y - a)) / (2 * step) for a in axis])
    ric = np.einsum("kkij->ij", dc) - np.einsum("jkik->ij", dc)
    ric += np.einsum("kkl,lij->ij", c, c) - np.einsum("kjl,lik->ij", c, c)
    g = metric(y)
    return ric + (3 - np.linalg.solve(g, ric).trace() / 2) * g


def geometry():
    trials = []
    for y in (
        np.zeros(4),
        np.array([0.0, 0.0, 0.0, 0.75]),
        np.array([0.05, -0.08, 0.12, 0.20]),
        np.array([-0.09, 0.08, -0.11, -0.2]),
    ):
        for alpha in (0.0, 0.125, 0.35):
            g, ell, k, d, t = survey(y, alpha)
            assert abs(ell @ np.linalg.solve(g, ell)) < 2e-13
            direct = numerical(y, alpha)
            target = (2 * alpha / (k * d)) * np.outer(ell, ell)
            trials.append((t, d, k, np.max(abs(direct - target))))
    changed = []
    for offset, stretch in ((0.02, 1.0), (0.0, 1.1)):
        y = np.array([0.05, -0.08, 0.12, 0.20])
        g, ell, k, d, t = survey(y, 0.35, offset, stretch)
        measured = numerical(y, 0.35, offset, stretch)
        changed.append(
            (ell @ np.linalg.solve(g, ell), np.linalg.solve(g, measured).trace())
        )
    return np.array(trials), np.array(changed)


def transverse():
    inp = HERE / "receipt.json"
    rec = json.loads(inp.read_text())
    assert rec["manifest"] == sky.registration()["manifest"]
    rng = np.random.default_rng(SEED)
    clocks = [drawn.clock(rng, z, 0.5) for z in (0.0, p.R)]
    centre, side = [b["rate"] for b in clocks]
    error = sqrt(26 / (2 * drawn.N))
    rate = [
        (side - error) / (centre + error),
        side / centre,
        (side + error) / (centre - error),
    ]
    bank = rec["ray"]
    f = p.settings()[-1]
    assert f.normal[-1] == 0
    held = bank["frames"][-1]
    n = held["trials_per_cell"]
    raw = e.slope(np.array(held["spatial"]), n, float(f.gain))
    v, w, _ = p.design()
    locations = p.R * np.array([[0, 0, 1.0], [0, 0, -1.0]])
    # Average opposite positions. All odd modes cancel. Even modes after one
    # step and removing the constant have generator loss exactly 12.
    even = p.probe(locations, v, w, p.visit(v, w)).mean(axis=0)
    coeff = 24 * sqrt(1 - p.R**2) * even / (float(p.ATTENUATION) * 16 / (3 * np.pi))
    val = coeff @ raw
    err = e.bound(f, coeff, n)
    r = bank["decoded"]["unsigned"]
    estimate, width = r["held_estimate"], r["held_width"] + 1e-9
    unsigned = np.array([estimate - width, estimate, estimate + width])
    return {
        "source_sha256": sha256(inp.read_bytes()).hexdigest(),
        "seed": SEED,
        "renewals": drawn.N,
        "clocks": clocks,
        "rate": rate,
        "spatial": [val - err, val, val + err],
        "linear_prediction": (rate * unsigned).tolist(),
        "radiation_prediction": (unsigned / rate[::-1]).tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    data = e.rounded(transverse())
    dst = HERE / "transverse.json"
    if opt.write:
        dst.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        e.replay(data, json.loads(dst.read_text()))
    print({k: v for k, v in data.items() if k != "clocks"})
    trials, controls = geometry()
    assert trials[:, 3].max() < 4e-6
    assert min(abs(controls[:, 1])) > 0.35
    print(
        "metric difference error", trials[:, 3].max(), "control traces", controls[:, 1]
    )


if __name__ == "__main__":
    main()
