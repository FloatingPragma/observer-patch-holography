"""Add actual contacts to the centred chart. A vacancy follows eight ordered swaps."""

import json
from math import sqrt
import numpy as np
from scipy.optimize import minimize
from . import centre, order
from .pack import A, HERE

PATH = [[397, 394, 441], [441, 443, 440, 392, 395, 394, 397]]


def events(data):
    rows = []
    for label, line in enumerate(PATH, 54):
        k = -1
        for h, j in zip(line, line[1:]):
            (a,) = np.flatnonzero(data["labels"][label - 1, h] == j)
            (b,) = np.flatnonzero(data["labels"][label - 1, j] == h)
            v, z = (
                int(data["words"][label - 1, h, a]),
                int(data["words"][label - 1, j, b]),
            )
            if a <= k or (v, z) != (12, 28):
                raise ValueError("not the original vacancy")
            rows.append([label, h, j, int(a), int(b), v, z])
            k = int(b)
    return rows


def relations(data, chart, extra, trace):
    """Propagate reachability on the original full graph before projecting it."""
    edges, groups = chart
    n = len(extra)
    size = n + len(trace)
    key = {(t, h): i for i, (t, h) in enumerate(extra)}
    moving = {(r, min(a, b), max(a, b)): n + i for i, (r, a, b, *_) in enumerate(trace)}
    active = [0] * 1280
    prev = [None] * size
    for t, layers in enumerate(groups, 1):
        if t > max(key)[0]:
            break
        for layer in layers:
            for a, b in edges[layer]:
                state = active[a] | active[b]
                slot = moving.get((t, int(a), int(b)))
                if slot is not None:
                    prev[slot] = state
                    state |= 1 << slot
                active[a] = active[b] = state
        for h in range(1280):
            event = key.get((t, h))
            if event is not None:
                prev[event] = active[h]
                active[h] |= 1 << event
    if not all(type(x) is int for x in prev):
        raise ValueError("missing appointment")
    return np.array([[bool(x & (1 << k)) for k in range(size)] for x in prev]).T


def constraints():
    info, data, _ = order.packet()
    wide = json.loads((HERE / "wide.json").read_text())
    trip = json.loads((HERE / "trip.json").read_text())
    other = wide["events"] + trip["events"][37:]
    local = [[t, A] for t in range(1, 56)]
    chart = order.earliest(info, data["labels"])
    trace = events(data)
    rel = relations(data, chart, local + other, trace)
    n = len(other) + len(trace)
    # Every new event has a central future close by 56. Extend once more to catch it.
    clocks = local + [[56, A], [57, A], [58, A]]
    full = relations(data, (chart[0], chart[1][:58]), clocks + other, trace)
    np.testing.assert_array_equal(full[-n:, -n:], rel[-n:, -n:])
    pf = []
    for j in range(len(clocks), len(full)):
        source = np.flatnonzero(full[: len(clocks), j])
        sink = np.flatnonzero(full[j, : len(clocks)])
        if not len(sink):
            raise ValueError("unbounded release")
        pf.append([int(source[-1] + 1) if len(source) else 0, int(sink[0] + 1)])
    if pf[:-8] != wide["bounds"] + trip["bounds"][37:]:
        raise ValueError("different contact direction")
    if not np.all(full[-8:, -8:][np.triu_indices(8, 1)]):
        raise ValueError("broken causal path")
    return wide, other, trace, full[-n:, -n:], np.array(pf, int)


def solve(rel, pf, wide):
    # Keep the entire 980-event fit fixed. Fit the 7 closes and 8 actual
    # exchanges together. The two detector contacts also sit on A's axis.
    saved = np.array(wide["solution"]["coordinates"]) / centre.GRID
    n = len(saved)
    if n != 130 or rel[n:, :n].any() or not rel[:n, n:].all():
        raise ValueError("cross-block relations need to enter the fit")
    rng = np.random.default_rng(166007)
    p, f = pf[n:].T
    for start in range(20):
        x = rng.normal(size=(len(p), 4))
        x[:, 0] = (p + f) / 2
        x[:, 1:] *= ((f - p - 1) / (2 * np.linalg.norm(x[:, 1:], axis=1)))[:, None]
        x[-8, 1:] = x[-1, 1:] = 0
        x[-8, 0] = 53.15
        x[-1, 0] = 54.85
        for margin in (0.05, 0.01, 0.001):
            loss = centre.energy(rel[n:, n:], pf[n:], margin)

            def fn(arr):
                y, g = loss(arr)
                g.reshape(-1, 4)[[-8, -1], 1:] = 0.0
                return y, g

            r = minimize(
                fn,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxiter=1000, ftol=1e-15, gtol=1e-10),
            )
            x = r.x.reshape(-1, 4)
            if r.fun < 0.05 * margin**2:
                coords = (
                    np.rint(np.vstack([saved, x]) * centre.GRID).astype(int).tolist()
                )
                gap = centre.validate(coords, rel, pf)
                return coords, gap, start, margin
    raise ValueError("no extension found")


def check(coords, rel, pf):
    gap = centre.validate(coords, rel, pf)
    row = np.array(coords[-8:]) / centre.GRID
    if np.any(row[[0, -1], 1:]):
        raise ValueError("detector away from origin")
    dt, *_ = np.diff(row, axis=0).T
    dx = np.linalg.norm(np.diff(row[:, 1:], axis=0), axis=1)
    return dict(
        minimum=gap,
        local_times=row[[0, -1], 0].tolist(),
        radii=np.linalg.norm(row[:, 1:], axis=1).tolist(),
        speeds=(dx / dt).tolist(),
        piecewise_proper_time=sum(
            sqrt(t * t - x * x) for t, x in zip(dt, dx, strict=True)
        ),
    )


def report():
    wide, other, trace, rel, pf = constraints()
    x, gap, start, margin = solve(rel, pf, wide)
    n = centre.SIZE + len(x)
    return dict(
        observer=A,
        grid=centre.GRID,
        total=n,
        pairs=n * (n - 1) // 2,
        events=other,
        contacts=trace,
        bounds=pf.tolist(),
        attempt=start,
        margin=margin,
        coordinates=x,
        diagnostics=check(x, rel, pf),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
