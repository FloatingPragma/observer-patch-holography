"""Constrain every comparison with 397's own modular record."""

import json
import numpy as np
from scipy.optimize import minimize

from . import dimension, order
from .pack import A

SIZE = 850
GRID = 100000


def energy(rel, pf, margin, hide=False, size=SIZE):
    n = len(rel)
    left, right = np.triu_indices(n, 1)
    if hide:
        known = ~((left >= 5) & (left < 37) & (right >= 37))
        left, right = left[known], right[known]
    sign = rel[left, right].astype(int) - rel[right, left].astype(int)
    target = np.where(sign, 1.0, -1.0)
    p, f = pf.T
    floor = np.where(p > 0, p, -1e6)
    ceiling = np.where(f <= size, f, 1e6)

    def fun(x):
        v = x.reshape(n, 4)
        dt = v[right, 0] - v[left, 0]
        delta = v[right, 1:] - v[left, 1:]
        norm = np.sqrt(np.sum(delta**2, axis=1) + 1e-18)
        time = np.where(sign, -sign, np.sign(dt))
        miss = np.maximum(0.0, margin + time * dt + target * norm)
        grad = np.empty((len(dt), 4))
        grad[:, 0] = time * miss
        grad[:, 1:] = delta * (target * miss / norm)[:, None]
        out = np.zeros_like(v)
        np.add.at(out, right, grad)
        np.add.at(out, left, -grad)
        r = np.sqrt(np.sum(v[:, 1:] ** 2, axis=1) + 1e-18)
        u = v[:, 0] - r
        w = v[:, 0] + r
        # p ≤ u < p+1, f−1 < w ≤ f on the receiving clock.
        a = np.minimum(0, u - floor - margin) + np.maximum(0, u - p - 1 + margin)
        b = np.maximum(0, w - ceiling + margin) + np.minimum(0, w - f + 1 - margin)
        out[:, 0] += a + b
        out[:, 1:] += v[:, 1:] * ((b - a) / r)[:, None]
        return 0.5 * (miss @ miss + a @ a + b @ b), out.ravel()

    return fun


def validate(coords, rel, pf, size=SIZE):
    gap = dimension.verify(coords, rel)
    for a, (p, f) in zip(coords, pf, strict=True):
        t, x, y, z = a
        r2 = x * x + y * y + z * z
        for v in range(1, size + 1):
            elapsed = t - v * GRID
            delta = elapsed**2 - r2
            if (
                delta == 0
                or (delta > 0 and elapsed > 0) != (v <= p)
                or (delta > 0 and elapsed < 0) != (v >= f)
            ):
                raise ValueError("central mismatch")
            gap = min(gap, abs(delta))
    return gap


def solve(rel, pf, trials=16, initial=None, verbose=False):
    rng = np.random.default_rng(dimension.SEED)
    p, f = pf.T
    for attempt in range(trials):
        x = rng.normal(size=(len(rel), 4))
        x[:, 0] = (p + f) / 2
        x[:, 1:] *= ((f - p - 1) / (2 * np.linalg.norm(x[:, 1:], axis=1)))[:, None]
        if initial is not None:
            x[: len(initial)] = initial
        for margin in (0.05, 0.005, 0.0005):
            fn = energy(rel, pf, margin)
            r = minimize(
                fn,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxiter=2500, maxcor=20, ftol=1e-14, gtol=1e-9),
            )
            x = r.x.reshape(-1, 4)
            if verbose:
                print(attempt, margin, r.fun, r.nit, flush=True)
            if r.fun < 0.05 * margin**2:
                coords = np.rint(x * GRID).astype(int).tolist()
                return dict(
                    coordinates=coords,
                    minimum=validate(coords, rel, pf),
                    start=attempt,
                    margin=margin,
                )
    return None


def constraints(info, packet, kind="main"):
    chart, points, _ = dimension.subset(info, packet)
    if kind == "wide":
        points.extend(
            (20, int(i))
            for i in np.flatnonzero(packet["sign"][19])
            if (20, int(i)) not in points
        )
    if kind == "trip":
        for t, h in [
            (54, 394),
            (54, 441),
            (55, 443),
            (55, 440),
            (55, 392),
            (55, 395),
            (55, 394),
        ]:
            points.append((t, h))
    rel = dimension.causal(points, chart)
    bounds = order.sweep(info, chart, "contacts")
    pf = np.array([bounds[:, t - 1, h] for t, h in points], int)
    if len(packet["labels"]) != SIZE or any(i == A for _, i in points):
        raise ValueError("wrong station")
    return points, rel, pf


def report(kind="main", verbose=False):
    info, data, _ = order.packet()
    points, rel, pf = constraints(info, data, kind)
    n = len(points) + SIZE
    result = solve(rel, pf, verbose=verbose)
    return dict(
        observer=A,
        grid=GRID,
        events=points,
        bounds=pf.tolist(),
        total=n,
        pairs=n * (n - 1) // 2,
        solution=result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
