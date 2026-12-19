"""Keep all measured links and the exact 68-hand order, allow other missed signals."""

import json
import sys
from scipy.optimize import minimize
import numpy as np

from .. import dimension
from . import pair, read


def stations(data):
    n = len(data["sign"])
    ticks = np.arange(1, n + 1)
    row = json.loads((read.HERE / "ticks.json").read_bytes())[0]
    p, f = np.asarray(row["intervals"]).T
    lag = ticks[None, :] - ticks[:, None]
    result = []
    for upto in [75, n]:
        tr = (ticks[:, None] <= upto) & (ticks[None, :] <= upto)
        came = ticks[:, None] <= p
        went = ticks[:, None] >= f
        result.append([int(lag[tr & came].min()), int(-lag[tr & went].max())])
    if result[0] != [7, 9]:
        raise ValueError("changed early thresholds")
    return result


def axes(n, separation=7.999):
    if separation == 0:
        return np.array(
            [[j, 0, 0, 0] for j in range(1, n + 1)]
            + [
                [j + 0.05, 8.45, 0, 0] if j < 10 else [j + 0.5, 7.4, 0, 0]
                for j in range(1, n + 1)
            ]
        )
    # The common separation is just inside the extremal 8 to avoid null pairs.
    return np.array(
        [[s + k, k * separation, 0.0, 0.0] for k in range(2) for s in range(1, n + 1)]
    )


def objective(events, graph, n, stations, margin):
    nodes = events[:n] + [events[n]]
    rel = np.zeros((n + 1, n + 1), bool)
    for j, e in enumerate(nodes):
        for i, p in enumerate(nodes):
            rel[j, i] = bool(graph[e][1] & graph[p][0])
    base = dimension.cost(rel)
    links = np.array(
        [
            [
                bool(graph[e][1] & graph[q][0]) or bool(graph[q][1] & graph[e][0])
                for q in events[n:]
            ]
            for e in events[:n]
        ]
    )
    # A causal connection is required only up to the last reaching and
    # from the first reached clock event. All intermediate comparisons with
    # the first close at 0 are already tested by the base objective.
    js = []
    for i, e in enumerate(events[:n]):
        for lo in [0, len(stations) // 2]:
            ids = np.flatnonzero(links[i, lo : lo + len(stations) // 2]) + lo
            for direction in (-1, 1):
                dest = [
                    j
                    for j in ids
                    if bool(graph[e][1] & graph[events[n + j]][0]) == (direction == 1)
                ]
                if dest:
                    js.append(
                        (i, min(dest) if direction == 1 else max(dest), direction)
                    )
    a, b, s = np.array(js).T

    def fun(x):
        pos = x.reshape(n, 4)
        loss, g = base(np.vstack((pos, stations[0])).ravel() / margin)
        g = g.reshape(-1, 4)[:n] * margin
        dt, *_ = (stations[b] - pos[a]).T
        dx = pos[a, 1:] - stations[b, 1:]
        r = np.sqrt((dx**2).sum(1) + 1e-20)
        v = np.maximum(0.0, margin + r - s * dt)
        np.add.at(g, a, np.column_stack([v * s, dx * (v / r)[:, None]]))
        return loss * margin**2 + v @ v / 2, g.ravel()

    return fun


def verify(events, graph, rows, n, sign):
    sharp = [i < n or sign[t - 1, h] != 0 for i, (t, h) in enumerate(events)]
    counter = dict(directed=0, spacelike=0, extra=0, extra_sharp=0, extra_clocks=0)
    gap = None
    for i, (t, x, y, z) in enumerate(rows):
        bit, future = graph[events[i]]
        for j, (s, a, b, c) in enumerate(rows[:i]):
            other, after = graph[events[j]]
            q = (t - s) ** 2 - (x - a) ** 2 - (y - b) ** 2 - (z - c) ** 2
            if q == 0:
                raise ValueError("null")
            gap = abs(q) if gap is None else min(gap, abs(q))
            if bit & after or other & future:
                if q < 0 or (t > s) != bool(bit & after):
                    raise ValueError("missed ordered pair")
                counter["directed"] += 1
            elif q < 0:
                counter["spacelike"] += 1
            else:
                if i <= n:
                    raise ValueError("extra pair inside original panel")
                counter["extra"] += 1
                counter["extra_sharp"] += int(sharp[i] and sharp[j])
                counter["extra_clocks"] += int(j >= n)
    return dict(**counter, minimum=gap)


def report(separation=7.999, key="six"):
    info, data = read.load()
    limits = stations(data)
    _, events, graph, rel, pf, _ = pair.inputs(key)
    n = len(rel)
    if events[n] != (1, 0):
        raise ValueError("wrong chart")
    clock = axes(len(data["sign"]), separation)
    early = json.loads((read.HERE / f"moving-{key}.json").read_bytes())
    x = np.asarray(early["coordinates"]) / early["grid"]
    x[:, 0] -= early["central_ticks"][0] / early["grid"] - 1
    rng = np.random.default_rng(166430)

    old = x.copy()
    for i in range(6):
        x = (
            old
            if i == 0
            else pair.initial(
                info, events[:n], pf, rng, [0, 0.3, 1.0, 0.05, 0.5, 0.2][i]
            )
        )
        if i >= 4:
            x[:, 1:] = rng.normal(size=(n, 3)) * 4
        for margin in (0.03, 0.0002):
            fn = objective(events, graph, n, clock, margin)
            result = minimize(
                fn,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxiter=4500, maxcor=30, ftol=1e-16, gtol=1e-10),
            )
            x = result.x.reshape(n, 4)
            print(result.fun, result.nit, file=sys.stderr)
            if result.fun < 0.05 * margin**2:
                rows = np.rint(np.vstack([x, clock]) * pair.GRID).astype(int).tolist()
                return dict(
                    start=i,
                    limits=limits,
                    panel=key,
                    offset=1 if separation else [0.05, 0.5],
                    separation=separation if separation else [8.45, 7.4],
                    grid=pair.GRID,
                    events=events[:n],
                    coordinates=rows[:n],
                    verified=verify(events, graph, rows, n, data["sign"]),
                )
    return dict(limits=limits, verified=None)


if __name__ == "__main__":
    print(json.dumps(report(float(sys.argv[1]), sys.argv[2]), indent=1))
