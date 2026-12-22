"""An interpolation check and a wider centred chart. No new sign data."""

import json
import numpy as np
from scipy.optimize import minimize
from . import centre, order
from .pack import A


def init(info, points, pf, rng, spread, origin=A):
    tri = info["faces"]
    xyz = order.travel.geometry.chart(tri).xyz[np.array(tri)].sum(1)
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    z = xyz[origin]
    x = np.cross(z, [0, 0, 1])
    x /= np.linalg.norm(x)
    vec = xyz[np.array(points)[:, 1]] @ np.stack([x, np.cross(z, x)]).T
    vec /= np.linalg.norm(vec, axis=1, keepdims=True)
    vec = np.column_stack((vec, rng.normal(size=len(vec)) * spread))
    vec /= np.linalg.norm(vec, axis=1, keepdims=True)
    p, f = pf.T
    r = (f - p - 1) / 2
    return np.column_stack(((p + f) / 2, vec * r[:, None]))


def evaluate(coords, rel, pf):
    first = 37
    n = len(rel)
    pairs = [(i, j) for i in range(first, n) for j in range(5, first)]
    hidden = np.zeros_like(rel)
    hidden[first:, 5:first] = True
    hidden[5:first, first:] = True
    known = rel & ~hidden
    # Include all central vertices as potential intermediate events for closure.
    ticks = np.arange(1, centre.SIZE + 1)
    train = np.block(
        [
            [known, pf[:, 1, None] <= ticks],
            [ticks[:, None] <= pf[:, 0], ticks[:, None] < ticks],
        ]
    )
    for k in range(len(train)):
        a = np.flatnonzero(train[:, k])
        if len(a):
            train[a] |= train[k]
    free = np.zeros_like(train)
    free[:n, :n] = hidden
    cannot = (~train & ~free) | train.T
    np.fill_diagonal(cannot, True)
    past = train | np.eye(len(train), dtype=bool)

    def allowed(i, j):
        if train[i, j] or train[j, i]:
            return False
        return not np.any(cannot[np.ix_(past[:, i], past[j])])

    stats = {k: np.zeros((3, 3), int) for k in ("fixed", "open")}
    fitted = np.zeros_like(rel)
    for i, a in enumerate(coords):
        for j, b in enumerate(coords[:i]):
            dt, *dx = [p - q for p, q in zip(a, b, strict=True)]
            if dt**2 > sum(x * x for x in dx):
                if dt > 0:
                    fitted[j, i] = True
                else:
                    fitted[i, j] = True
    if np.any((fitted != rel) & ~hidden):
        raise ValueError("missed a training relation")
    centre.validate(coords, fitted, pf)
    for i, j in pairs:
        fixed = train[i, j] or train[j, i] or (not allowed(i, j) and not allowed(j, i))
        truth = int(rel[i, j]) + 2 * int(rel[j, i])
        predicted = int(fitted[i, j]) + 2 * int(fitted[j, i])
        stats["fixed" if fixed else "open"][truth, predicted] += 1
    return {k: v.tolist() for k, v in stats.items()}


def fit(info, points, rel, pf, hide, verbose=False):
    rng = np.random.default_rng(166002)
    for k in range(10):
        x = init(info, points, pf, rng, (0.2, 0.6, 1, 0.04)[k % 4])
        for m in (0.07, 0.015, 0.003, 0.0003):
            fn = centre.energy(rel, pf, m, hide)
            r = minimize(
                fn,
                x.ravel(),
                method="L-BFGS-B",
                jac=True,
                options=dict(maxcor=35, maxiter=3500, ftol=1e-15, gtol=1e-9),
            )
            x = r.x.reshape(-1, 4)
            if verbose:
                print(k, m, r.fun, r.nit, flush=True)
            if r.fun < 0.05 * m * m:
                coords = np.rint(x * centre.GRID).astype(int).tolist()
                value = dict(start=k, coordinates=coords, margin=m)
                if hide:
                    value["prediction"] = evaluate(coords, rel, pf)
                else:
                    value["minimum"] = centre.validate(coords, rel, pf)
                n = len(points) + centre.SIZE
                return dict(
                    observer=A,
                    grid=centre.GRID,
                    events=points,
                    bounds=pf.tolist(),
                    total=n,
                    pairs=n * (n - 1) // 2,
                    solution=value,
                )
    return None


def run(hide, verbose=False):
    info, data, _ = order.packet()
    points, rel, pf = centre.constraints(info, data, "wide")
    return fit(info, points, rel, pf, hide, verbose)


if __name__ == "__main__":
    print(json.dumps(run(False), indent=1))
