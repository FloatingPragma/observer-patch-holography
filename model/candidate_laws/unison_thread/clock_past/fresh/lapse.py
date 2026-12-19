"""Retain the reference clock but let its conformal coordinate spacing vary."""

import json
import sys
import numpy as np
from scipy.optimize import minimize

from . import axis
from .. import certify, extend

GRID = 1_000_000


def objective(rel, bounds, length, margin, variation, selected=None):
    n = len(rel)
    p, f = bounds.T
    left, right = np.triu_indices(n, 1) if selected is None else selected
    s = rel[left, right].astype(int) - rel[right, left].astype(int)
    weight = np.where(s, 1.0, -1.0)

    def fun(x):
        if x.size != 4 * n + length:
            raise ValueError("clock length")
        coords = x[: 4 * n].reshape(n, 4)
        t = np.r_[-1e8, x[4 * n :], 1e8]
        dt = coords[right, 0] - coords[left, 0]
        dx = coords[right, 1:] - coords[left, 1:]
        r = np.sqrt(np.sum(dx**2, axis=1) + 1e-20)
        sign = np.where(s, -s, np.sign(dt))
        err = np.maximum(0, margin + dt * sign + r * weight)
        h = np.column_stack((sign * err, dx * (weight * err / r)[:, None]))
        grad = np.zeros_like(coords)
        np.add.at(grad, left, -h)
        np.add.at(grad, right, h)
        loss = err @ err
        d = np.zeros_like(t)
        radius = np.sqrt(np.sum(coords[:, 1:] ** 2, axis=1) + 1e-20)
        for side, lo, hi in [(-1, p, p + 1), (1, f - 1, f)]:
            y = coords[:, 0] + side * radius
            a = np.minimum(0, y - t[lo] - margin)
            b = np.maximum(0, y - t[hi] + margin)
            loss += a @ a + b @ b
            np.add.at(d, lo, -a)
            np.add.at(d, hi, -b)
            grad[:, 0] += a + b
            grad[:, 1:] += coords[:, 1:] * (side * (a + b) / radius)[:, None]
        steps = np.diff(t[1:-1]) - 1
        bad = steps - np.clip(steps, -variation, variation)
        loss += bad @ bad
        d[1:-2] -= bad
        d[2:-1] += bad
        return loss / 2, np.r_[grad.ravel(), d[1:-1]]

    return fun


def solve(home, key):
    info, clock, graph, panels = axis.packet(home)
    rest, rel, pf = axis.constraints(clock, graph, panels[key])
    n = len(rest)
    length = int(pf[:, 1].max()) + 1
    if length > len(clock):
        raise ValueError("missing endpoint")
    rng = np.random.default_rng(166411)
    for start in range(3):
        x = extend.init(info, rest, pf, rng, [0.3, 1, 0.05][start], home)
        initial = np.r_[x.ravel(), np.arange(1, length + 1)]
        for bound in [0.05, 0.25, 0.5, 0.9]:
            m = 0.0005
            fn = objective(rel, pf, length, m, bound)
            result = minimize(
                fn,
                initial,
                jac=True,
                method="L-BFGS-B",
                options=dict(maxiter=3000, maxcor=45, ftol=1e-16, gtol=1e-11),
            )
            initial = result.x
            print(home, key, start, bound, result.fun, file=sys.stderr, flush=True)
            if result.fun >= 0.01 * m**2:
                continue
            y = np.rint(initial * GRID).astype(int)
            coordinates = y[: 4 * n].reshape(n, 4).tolist()
            ticks = y[4 * n :].tolist()
            steps = np.diff(ticks)
            if min(steps) <= 0:
                raise ValueError("reversed clock")
            ticks.extend(
                [ticks[-1] + GRID * i for i in range(1, len(clock) - length + 1)]
            )
            coords = coordinates + [[t, 0, 0, 0] for t in ticks]
            return dict(
                home=home,
                panel=key,
                grid=GRID,
                events=rest,
                start=start,
                varied_ticks=length,
                minimum=int(min(steps)),
                maximum=int(max(steps)),
                ticks=ticks,
                coordinates=coordinates,
                verified=certify.verify_pairs(rest + clock, coords, graph),
            )
    return None


if __name__ == "__main__":
    print(json.dumps(solve(int(sys.argv[1]), sys.argv[2]), indent=1))
