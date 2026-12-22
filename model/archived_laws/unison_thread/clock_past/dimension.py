"""A lower bound from comparable and incomparable signs, and a finite chart."""

import json
import numpy as np
from scipy.optimize import minimize
from . import find, order

T = 20
N = 5
SEED = 166020


def subset(info, packet):
    chart = order.earliest(info, packet["labels"])
    sites, events, mask = find.profiles(chart, packet["sign"], T)
    trial, chosen, sets = find.find(mask, N, SEED, 30000)
    picked = [(v & -v).bit_length() - 1 for v in sets]
    points = [(T, int(v)) for v in sites[chosen]] + [
        tuple(map(int, x)) for x in events[picked]
    ]
    if len(set(points)) != len(points):
        raise ValueError("duplicate event")
    return (
        chart,
        points,
        dict(
            trial=trial,
            query_counts=[x.bit_count() for x in sets],
            available=len(events),
            source_candidates=len(sites),
        ),
    )


def causal(points, chart):
    # Bit i is set at a site exactly when it has access to event i.
    edges, groups = chart
    state = np.zeros(
        int(edges.max()) + 1, dtype=object if len(points) > 63 else np.uint64
    )
    past = []
    for t in range(1, max(p[0] for p in points) + 1):
        for layer in groups[t - 1]:
            i, j = edges[layer].T
            state[i] = state[j] = state[i] | state[j]
        for k, (q, h) in enumerate(points):
            if q == t:
                past.append((k, int(state[h])))
                state[h] |= 1 << k
    return np.array(
        [[bool(x & (1 << i)) for i in range(len(points))] for _, x in sorted(past)]
    ).T


def validate(related, degree=N):
    comparable = related | related.T
    masks = comparable[:degree, degree:].T @ (1 << np.arange(degree))
    np.testing.assert_array_equal(masks, np.arange(1 << degree))


def cost(ordering):
    n = len(ordering)
    a, b = np.triu_indices(n, 1)
    sign = ordering[a, b].astype(int) - ordering[b, a].astype(int)

    def energy(x):
        p = x.reshape(n, 4)
        diff = p[b] - p[a]
        time, offset = diff[:, 0], diff[:, 1:]
        r = np.linalg.norm(offset, axis=1)
        weight = np.where(sign, 1.0, -1.0)
        dt = np.where(sign, -sign, np.sign(time))
        v = np.maximum(0.0, 1 + weight * r + dt * time)
        grad = np.empty_like(diff)
        grad[:, 0] = dt * v
        grad[:, 1:] = offset * (v * weight / np.maximum(r, 1e-10))[:, None]
        total = np.zeros_like(p)
        np.add.at(total, b, grad)
        np.add.at(total, a, -grad)
        return v @ v / 2, total.ravel()

    return energy


def verify(x, relations):
    margin = None
    for i, a in enumerate(x):
        for j, b in enumerate(x[:i]):
            dt, *dx = [u - v for u, v in zip(a, b, strict=True)]
            interval = dt**2 - sum(d * d for d in dx)
            if (
                not interval
                or (interval > 0 and dt > 0) != relations[j, i]
                or (interval > 0 and dt < 0) != relations[i, j]
            ):
                raise ValueError(f"bad interval {j} {i}")
            margin = min(abs(interval), margin) if margin is not None else abs(interval)
    return margin


def embed(ordering, points, trials=20, verbose=False):
    rng = np.random.default_rng(SEED)
    fn = cost(ordering)
    for k in range(trials):
        x = rng.normal(size=(len(ordering), 4)) * 2
        if k % 2 == 0:
            x[:, 0] = (ordering.sum(0) - ordering.sum(1)) * 0.2
        result = minimize(
            fn,
            x.ravel(),
            method="L-BFGS-B",
            jac=True,
            options=dict(maxiter=1800, maxcor=35),
        )
        if verbose:
            print(k, result.fun, result.nit, flush=True)
        if result.fun < 0.1:
            pts = np.rint(result.x.reshape(-1, 4) * 10).astype(int).tolist()
            return dict(
                attempt=k + 1, min_squared_margin=verify(pts, ordering), tx_yz=pts
            )
    return None


def report(verbose=False):
    info, packet, _ = order.packet()
    chart, points, stats = subset(info, packet)
    rel = causal(points, chart)
    validate(rel)
    solution = embed(rel, points, verbose=verbose)
    return dict(
        search=stats,
        events=[[t, h, int(packet["sign"][t - 1, h])] for t, h in points],
        comparable=int(rel.sum()),
        pairs=len(rel) * (len(rel) - 1) // 2,
        future=[np.flatnonzero(r).tolist() for r in rel],
        chart=solution,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
