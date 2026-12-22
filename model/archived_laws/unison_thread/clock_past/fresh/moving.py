"""Let the second receiver move. Verify every pair after fitting the boundaries."""

import json
import sys
import numpy as np
from scipy.optimize import minimize

from . import lapse, pair
from .. import certify

GRID = lapse.GRID


def constraints(rel, pf, both):
    n, m = len(rel), len(both)
    graph = np.zeros((n + m, n + m), bool)
    chosen = np.zeros_like(graph)
    graph[:n, :n] = rel
    chosen[:n, :n] = np.triu(np.ones_like(rel), 1)
    for i, (p, f) in enumerate(pf[1]):
        graph[n : n + p, i] = True
        graph[i, n + f - 1 :] = True
        for t in (p, p + 1, f - 1, f):
            if 1 <= t <= m:
                chosen[i, n + t - 1] = True
    k = np.arange(n, n + m - 1)
    graph[k, k + 1] = chosen[k, k + 1] = True
    return graph, np.vstack([pf[0], both]), np.nonzero(chosen)


def solve(key):
    info, events, graph, rel, pf, both = pair.inputs(key)
    n, m = len(rel), len(both)
    rng = np.random.default_rng(166431)
    partial, bounds, edges = constraints(rel, pf, both)
    attempts = []
    for i, noise in enumerate((0.3, 1.0, 0.05)):
        initial = pair.initial(info, events[:n], pf, rng, noise)
        station = np.zeros((m, 4))
        station[:, 0] = np.arange(1, m + 1)
        station[:, 1] = pair.R
        x = np.r_[initial.ravel(), station.ravel(), np.arange(1, m + 1)]
        for width in (0, 0.25, 0.7, 0.99):
            margin = 0.0005
            fn = lapse.objective(partial, bounds, m, margin, width, edges)
            result = minimize(
                fn,
                x,
                jac=True,
                method="L-BFGS-B",
                options=dict(maxcor=35, maxiter=2900, ftol=1e-16, gtol=1e-11),
            )
            x = result.x
            attempts.append([i, width, result.fun, result.nit])
            print(attempts[-1], file=sys.stderr, flush=True)
            if result.fun < 0.04 * margin**2:
                integers = np.rint(x * GRID).astype(int)
                coords = integers[:-m].reshape(n + m, 4).tolist()
                ticks = integers[-m:].tolist()
                rows = coords[:n] + [[t, 0, 0, 0] for t in ticks] + coords[n:]
                verified = certify.verify_pairs(events, rows, graph)
                return dict(
                    panel=key,
                    grid=GRID,
                    attempts=attempts,
                    events=events[:n],
                    coordinates=coords[:n],
                    central_ticks=ticks,
                    travelling_clock=coords[n:],
                    verified=verified,
                )
    return dict(panel=key, attempts=attempts, verified=None)


if __name__ == "__main__":
    print(json.dumps(solve(sys.argv[1]), indent=1))
