"""Test a single chart with two stationary reference lines, both separately timed."""

import json
import sys

import numpy as np
from scipy.optimize import minimize

from .. import certify, dimension, order
from . import read, lapse

R = 10
GRID = lapse.GRID


def inputs(name):
    info, data = read.load()
    doc = json.loads((read.HERE / "panel.json").read_bytes())
    if name == "five":
        doc = doc["five"]
    clock = [[(t, h) for t in range(1, len(data["sign"]) + 1)] for h in (0, 1279)]
    rest = [
        p
        for p in map(tuple, doc["anchors"] + list(doc["queries"].values()))
        if p[1] not in (0, 1279)
    ]
    events = rest + clock[0] + clock[1]
    rev = certify.mates(data["labels"], data["words"], data["sign"])
    graph = certify.successors(rev, events)
    rel = np.zeros((len(rest), len(rest)), bool)
    for i, e in enumerate(rest):
        rel[i, certify.future(graph, e, rest)] = True
    pf = np.array([[certify.boundaries(graph, e, c) for e in rest] for c in clock])
    both = np.array([certify.boundaries(graph, e, clock[0]) for e in clock[1]])
    return info, events, graph, rel, pf, both


def cost(rel, pf, both, margin, variation):
    n = len(rel)
    m = len(both)
    inner = dimension.cost(rel)

    def fun(x):
        values = x[: 4 * n].reshape(n, 4)
        times = x[4 * n :].reshape(2, m)
        loss, g = inner(values.ravel() / margin)
        loss *= 2 * margin**2
        g = g.reshape(n, 4) * margin
        d = np.zeros((2, m + 2))
        for k in range(2):
            a = values[:, 1:].copy()
            a[:, 0] -= k * R
            radius = np.sqrt((a**2).sum(1) + 1e-20)
            t = np.r_[-1e8, times[k], 1e8]
            p, f = pf[k].T
            for side, lo, hi in [(-1, p, p + 1), (1, f - 1, f)]:
                loc = values[:, 0] + side * radius
                left = np.minimum(0, loc - t[lo] - margin)
                right = np.maximum(0, loc - t[hi] + margin)
                loss += left @ left + right @ right
                np.add.at(d[k], lo, -left)
                np.add.at(d[k], hi, -right)
                g[:, 0] += left + right
                g[:, 1:] += a * (side * (left + right) / radius)[:, None]
            if k == 0:
                p, f = both.T
                for side, lo, hi in [(-1, p, p + 1), (1, f - 1, f)]:
                    loc = times[1] + side * R
                    left = np.minimum(0, loc - t[lo] - margin)
                    right = np.maximum(0, loc - t[hi] + margin)
                    loss += left @ left + right @ right
                    np.add.at(d[0], lo, -left)
                    np.add.at(d[0], hi, -right)
                    d[1, 1:-1] += left + right
        gap = np.diff(times) - 1
        hinge = gap - np.clip(gap, -variation, variation)
        loss += (hinge**2).sum()
        d[:, 1:-2] -= hinge
        d[:, 2:-1] += hinge
        return loss / 2, np.r_[g.ravel(), d[:, 1:-1].ravel()]

    return fun


def initial(info, rest, pf, rng, noise):
    tri = info["faces"]
    xyz = order.travel.geometry.chart(tri).xyz[np.asarray(tri)].sum(1)
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    z = xyz[0]
    y = np.cross(z, xyz[1279])
    y /= np.linalg.norm(y)
    vec = xyz[np.array(rest)[:, 1]] @ np.stack([np.cross(y, z), y]).T
    vec /= np.linalg.norm(vec, axis=1, keepdims=True)
    vec = np.column_stack([vec, rng.normal(size=len(vec)) * noise])
    vec /= np.linalg.norm(vec, axis=1, keepdims=True)
    p, f = pf[0].T
    return np.column_stack([(p + f) / 2, vec * ((f - p - 1) / 2)[:, None]])


def coordinates(rows, ticks):
    return rows + [
        [t, k * R * GRID, 0, 0] for k, line in enumerate(ticks) for t in line
    ]


def report(name):
    info, events, graph, rel, pf, both = inputs(name)
    n = len(rel)
    rng = np.random.default_rng(166416)
    attempts = []
    for i in range(3):
        pos = initial(info, events[:n], pf, rng, [0.3, 1, 0.04][i])
        x = np.r_[pos.ravel(), np.tile(np.arange(1, len(both) + 1), 2)]
        for bound in (0.5, 0.9, 0.995):
            m = 0.0005
            fn = cost(rel, pf, both, m, bound)
            result = minimize(
                fn,
                x,
                jac=True,
                method="L-BFGS-B",
                options=dict(maxiter=3500, maxcor=35, ftol=1e-16, gtol=1e-11),
            )
            x = result.x
            attempts.append([i, bound, result.fun, result.nit])
            print(attempts[-1], file=sys.stderr, flush=True)
            if result.fun < 0.05 * m**2:
                pts = np.rint(x * GRID).astype(int)
                ticks = pts[4 * n :].reshape(2, -1).tolist()
                rows = pts[: 4 * n].reshape(n, 4).tolist()
                fit = certify.verify_pairs(events, coordinates(rows, ticks), graph)
                return dict(
                    panel=name,
                    origin=[0, 1279],
                    grid=GRID,
                    station_separation=R,
                    attempts=attempts,
                    events=events[:n],
                    coordinates=rows,
                    ticks=ticks,
                    verified=fit,
                )
    return dict(panel=name, attempts=attempts, verified=None)


if __name__ == "__main__":
    print(json.dumps(report(sys.argv[1]), indent=1))
