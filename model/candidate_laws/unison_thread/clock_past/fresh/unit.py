"""Can a moving receiver have a full unit of flat proper time per tick?"""

import json
import sys
import numpy as np
from scipy.optimize import minimize
from .. import dimension
from . import pair, delay, read

GRID = pair.GRID
STOP = 50


def budget(rel, pf, both, selected, m):
    n = len(rel)
    base = dimension.cost(selected)
    # Comparing only to the bounding close on each side suffices for
    # preservation along a timelike chain. Verify every pair at the end.
    ti, tj = [], []
    for i, (p, f) in enumerate(pf[1]):
        if p > 0:
            ti.append(n + p - 1)
            tj.append(i)
        if f <= len(both):
            ti.append(i)
            tj.append(n + f - 1)
    a, b = np.array(ti), np.array(tj)
    if max(max(a), max(b)) >= n + STOP:
        raise ValueError("late hand")
    lower, upper = np.vstack((pf[0], both[:STOP])).T.copy()
    lag = np.arange(STOP, len(both) + 1)
    lower[-1] = max(both[STOP - 1 :, 0] - lag) + STOP
    upper[-1] = min(both[STOP - 1 :, 1] - lag) + STOP
    lower[lower == 0] = -1000000

    def fun(raw):
        x = raw.reshape(n + STOP, 4)
        cost, g = base(np.vstack([x[:n], [1, 0, 0, 0]]).ravel() / m)
        grad = np.zeros_like(x)
        grad[:n] = g.reshape(-1, 4)[:n] * m
        cost *= 2 * m * m
        r = np.sqrt((x[:, 1:] ** 2).sum(1) + 1e-20)
        left = np.maximum(0, m + lower + r - x[:, 0])
        right = np.maximum(0, m + x[:, 0] + r - upper)
        grad[:, 0] += right - left
        grad[:, 1:] += x[:, 1:] * ((left + right) / r)[:, None]
        cost += left @ left + right @ right
        delta = x[b] - x[a]
        d = np.sqrt((delta[:, 1:] ** 2).sum(1) + 1e-20)
        loss = np.maximum(0, m + d - delta[:, 0])
        v = np.column_stack((-loss, delta[:, 1:] * (loss / d)[:, None]))
        np.add.at(grad, b, v)
        np.add.at(grad, a, -v)
        cost += loss @ loss
        diff = np.diff(x[n:], axis=0)
        target = np.sqrt(1 + (diff[:, 1:] ** 2).sum(1))
        short = np.maximum(0, m + target - diff[:, 0])
        v = np.column_stack((-short, diff[:, 1:] * (short / target)[:, None]))
        grad[n + 1 :] += v
        grad[n:-1] -= v
        return (cost + short @ short) / 2, grad.ravel()

    return fun


def check(events, graph, rest, path, sign):
    central = [[j * GRID, 0, 0, 0] for j in range(1, len(sign) + 1)]
    step = []
    for p, q in zip(path, path[1:]):
        t, *x = [b - a for a, b in zip(p, q, strict=True)]
        proper = t * t - sum(u * u for u in x)
        if proper < GRID**2 or t <= 0:
            raise ValueError("insufficient duration")
        step.append(proper)
    return dict(
        **delay.verify(events, graph, rest + central + path, len(rest), sign),
        min_square=min(step),
        max_square=max(step),
        long=sum(v > GRID**2 for v in step),
    )


def report(key):
    info, events, graph, rel, pf, both = pair.inputs(key)
    n = len(rel)
    if events[n] != (1, 0):
        raise ValueError("wrong origin")
    subset = events[: n + 1]
    selected = np.array(
        [[bool(graph[i][1] & graph[j][0]) for j in subset] for i in subset]
    )
    rng = np.random.default_rng(166430)
    early = json.loads((read.HERE / f"moving-{key}.json").read_text())
    attempts = []
    for i in range(4):
        pos = np.asarray(early["coordinates"]) / early["grid"]
        pos[:, 0] -= early["central_ticks"][0] / early["grid"] - 1
        if i:
            pos = pair.initial(info, events[:n], pf, rng, [0, 0.3, 1, 0.05][i])
        x = np.vstack([pos, delay.axes(STOP, 0)[STOP:]]).ravel()
        for margin in (0.03, 0.001, 0.00005):
            fn = budget(rel, pf, both, selected, margin)
            result = minimize(
                fn,
                x,
                jac=True,
                method="L-BFGS-B",
                options=dict(maxiter=4000, maxcor=32, gtol=1e-11, ftol=1e-16),
            )
            x = result.x
            attempts.append([i, margin, result.fun, result.nit])
            print(attempts[-1], file=sys.stderr, flush=True)
            if result.fun < 0.01 * margin**2:
                coords = np.rint(x.reshape(-1, 4) * GRID).astype(int).tolist()
                path = coords[n:]
                while len(path) < len(both):
                    path.append([path[-1][0] + GRID, *path[-1][1:]])
                return dict(
                    panel=key,
                    grid=GRID,
                    attempts=attempts,
                    events=events[:n],
                    coordinates=coords[:n],
                    traveller=path,
                    verified=check(
                        events, graph, coords[:n], path, read.load()[1]["sign"]
                    ),
                )
    return dict(panel=key, attempts=attempts, verified=None)


if __name__ == "__main__":
    print(json.dumps(report(sys.argv[1]), indent=1))
