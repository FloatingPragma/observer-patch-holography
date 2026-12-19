"""Try reflecting every comparison between hand readings in the joint chart."""

import json
import sys
import numpy as np
from scipy.optimize import minimize
from . import pair, read, unit

GRID = pair.GRID


def constraints(rel, pf, both, sign):
    n, m = len(rel), len(both)
    sharp = [np.flatnonzero(sign[:, h]) + 1 for h in (0, 1279)]
    bounds = np.vstack((pf[0], both))
    lo, hi = bounds.T.copy()
    cap = np.full(n + m, 10**6)
    floor = -cap.copy()
    for k in [*range(n), *(n + sharp[1] - 1)]:
        middle = sharp[0][(sharp[0] > lo[k]) & (sharp[0] < hi[k])]
        if len(middle):
            cap[k] = middle.min()
            floor[k] = middle.max()
    lo[lo == 0] = -(10**6)
    hi[hi > m] = 10**6
    left, right = np.triu_indices(n, 1)
    links = rel[left, right].astype(int) - rel[right, left].astype(int)
    rows = list(zip(left, right, links, strict=True))
    for i, (p, f) in enumerate(pf[1]):
        if p > 0:
            rows.append((i, n + p - 1, -1))
        if f <= m:
            rows.append((i, n + f - 1, 1))
        mid = sharp[1][(sharp[1] > p) & (sharp[1] < f)]
        if len(mid):
            rows.extend((i, n + j - 1, 0) for j in {mid.min(), mid.max()})
    return (lo, cap, floor, hi), np.asarray(rows).T


def objective(n, bounds, links, margin):
    i, j, sg = links
    direction = np.where(sg, 1.0, -1.0)
    lo, cap, floor, hi = bounds

    def fun(raw):
        x = raw.reshape(-1, 4)
        g = np.zeros_like(x)
        diff = x[j] - x[i]
        r = np.sqrt((diff[:, 1:] ** 2).sum(1) + 1e-20)
        slope = np.where(sg, -sg, np.sign(diff[:, 0]))
        err = np.maximum(0, margin + r * direction + slope * diff[:, 0])
        v = np.column_stack([slope * err, diff[:, 1:] * (direction * err / r)[:, None]])
        np.add.at(g, j, v)
        np.add.at(g, i, -v)
        loss = err @ err
        rho = np.sqrt((x[:, 1:] ** 2).sum(1) + 1e-20)
        for a, b, k in [(lo, cap, -1), (floor, hi, 1)]:
            z = x[:, 0] + k * rho
            e = np.minimum(0, z - a - margin) + np.maximum(0, z - b + margin)
            g[:, 0] += e
            g[:, 1:] += x[:, 1:] * (k * e / rho)[:, None]
            loss += e @ e
        d = np.diff(x[n:], axis=0)
        target = np.sqrt(1 + (d[:, 1:] ** 2).sum(1))
        gap = np.maximum(0, margin + target - d[:, 0])
        v = np.column_stack([-gap, d[:, 1:] * (gap / target)[:, None]])
        g[n + 1 :] += v
        g[n:-1] -= v
        return (loss + gap @ gap) / 2, g.ravel()

    return fun


def report(key):
    _, events, graph, rel, pf, both = pair.inputs(key)
    sign = read.load()[1]["sign"]
    n = len(rel)
    bounds, links = constraints(rel, pf, both, sign)
    attempts = []
    for name in ("unit", "moving"):
        d = json.loads((read.HERE / f"{name}-{key}.json").read_bytes())
        pos = d["coordinates"] + d.get("traveller", d.get("travelling_clock"))
        x = np.array(pos).ravel() / GRID
        for m in (0.0001, 0.00001):
            fn = objective(n, bounds, links, m)
            result = minimize(
                fn,
                x,
                jac=True,
                method="L-BFGS-B",
                options=dict(maxiter=6000, maxcor=30, ftol=1e-16, gtol=1e-11),
            )
            x = result.x
            attempts.append([name, m, result.fun, result.nit])
            print(attempts[-1], file=sys.stderr, flush=True)
            if result.fun < 0.01 * m**2:
                rows = np.rint(x.reshape(-1, 4) * GRID).astype(int).tolist()
                stat = unit.check(events, graph, rows[:n], rows[n:], sign)
                if stat["extra_sharp"]:
                    raise ValueError("sharp discrepancy")
                return dict(
                    panel=key,
                    grid=GRID,
                    attempts=attempts,
                    events=events[:n],
                    coordinates=rows[:n],
                    traveller=rows[n:],
                    verified=stat,
                )
    return dict(panel=key, attempts=attempts, verified=None)


if __name__ == "__main__":
    print(json.dumps(report(sys.argv[1]), indent=1))
