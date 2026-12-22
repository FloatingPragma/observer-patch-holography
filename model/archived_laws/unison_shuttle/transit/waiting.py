"""Can coordinates inferred before close 501 bound later route thresholds?"""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize

from . import surveys, timing
from .ranges import HERE, STATIONS

TRAIN, TOTAL = 500, 900
SCALE = 200000
A, B = np.triu_indices(5, 1)
CLOCKS = (("static", 0), ("growing", -1), ("shrinking", 1))


def limits(training):
    if len(training) != TRAIN or training.max() > TRAIN + 1:
        raise ValueError("expected only the training thresholds")
    n = np.arange(1, TRAIN + 1)[:, None, None]
    d = training - n
    minimum = np.where(training <= TRAIN, d, TRAIN + 1).min(0)
    maximum = d.max(0)
    if minimum.max() > TRAIN:
        raise ValueError("pair never reached")
    return minimum, maximum


def line(low, high):
    """Try every order. Tighten both endpoints in integer subunits of a write."""
    choices = np.array([p for p in permutations(range(5)) if p[0] < p[-1]])
    pos = np.argsort(choices, axis=1)
    i, j = np.where(pos[:, A] < pos[:, B], A, B), np.where(pos[:, A] < pos[:, B], B, A)
    k = np.arange(len(choices))[:, None]

    def fit(margin):
        m = np.zeros((len(choices), 5, 5), dtype=np.int64)
        m[k, i, j] = high * SCALE - margin
        m[k, j, i] = -(low * SCALE + max(margin, 1))
        for v in range(5):
            m = np.minimum(m, m[:, :, v, None] + m[:, None, v, :])
        ok = np.flatnonzero(np.min(np.diagonal(m, axis1=1, axis2=2), axis=1) >= 0)
        return m[ok[0], 0, :, None] if len(ok) else None

    result = fit(0)
    if result is None:
        return None
    a, b = 0, int(SCALE * high.max()) + 1
    while b - a > 1:
        c = (a + b) // 2
        point = fit(c)
        if point is None:
            b = c
        else:
            a, result = c, point
    return result


def clouds(low, high, dimension):
    # Optimize the common spatial margin. Only checked integer distances
    # can certify existence. These searches cannot certify nonexistence.
    means = (low + high) / 2
    sq = np.zeros((5, 5))
    sq[A, B] = sq[B, A] = means**2
    gram = (sq[0, :, None] + sq[None, 0, :] - sq) / 2
    v, U = np.linalg.eigh(gram)
    base = U[:, -dimension:] * np.sqrt(np.maximum(v[-dimension:], 0.01))
    rng = np.random.default_rng(1912)
    delta = np.eye(5)[A, 1:] - np.eye(5)[B, 1:]

    def edges(u):
        return delta @ u[:-1].reshape(4, dimension)

    def constraint(u):
        r = np.linalg.norm(edges(u), axis=1)
        return np.r_[r - low, high - r] - u[-1]

    def jac(u):
        diff = edges(u)
        normal = diff / np.maximum(np.linalg.norm(diff, axis=1)[:, None], 1e-11)
        j = (delta[:, :, None] * normal[:, None, :]).reshape(10, -1)
        return np.column_stack((np.vstack((j, -j)), -np.ones(20)))

    objective = np.r_[np.zeros(4 * dimension), -1.0]
    best = None
    for j in range(12):
        initial = base[1:] - base[0] if j == 0 else rng.normal(size=(4, dimension)) * 4
        result = minimize(
            lambda u: -u[-1],
            np.r_[initial.ravel(), -15.0],
            method="SLSQP",
            jac=lambda _: objective,
            constraints=dict(type="ineq", fun=constraint, jac=jac),
            options=dict(maxiter=300, ftol=1e-10),
        )
        x = np.vstack((np.zeros(dimension), result.x[:-1].reshape(4, dimension)))
        x = np.rint(x * SCALE).astype(np.int64)
        if np.linalg.matrix_rank(x) < dimension:
            continue
        d = np.linalg.norm(x[A] - x[B], axis=1) / SCALE
        margin = float(np.minimum(d - low, high - d).min())
        if margin > 0 and (best is None or margin > best[0]):
            best = (margin, x)
    return None if best is None else best[1]


def model(lo, hi, dimension):
    for s in range(int(np.max(hi - lo)), int(hi.max()) + 1):
        low = np.maximum(0, hi - 1 - s)
        x = line(low, lo) if dimension == 1 else clouds(low, lo, dimension)
        if x is not None:
            distances = np.sum((x[A] - x[B]) ** 2, axis=1)
            assert np.all(distances > (low * SCALE) ** 2)
            assert np.all(distances <= (lo * SCALE) ** 2)
            return dict(dimension=dimension, wait=s, coordinates=x.tolist())
    raise ValueError("no placement found")


def fit(training):
    lo, hi = limits(training)
    lower = np.maximum(hi, hi.T)[A, B]
    upper = np.minimum(lo, lo.T)[A, B]
    return dict(
        small=lo.tolist(),
        large=hi.tolist(),
        directed=int((hi - lo).max()),
        reciprocal=int((lower - upper).max()),
        models=[model(upper, lower, d) for d in (1, 2, 3)],
    )


def predictions(model, sign, n):
    x = np.array(model["coordinates"], dtype=np.int64)
    distances = np.sum((x[:, None, :] - x[None, :, :]) ** 2, axis=2)
    start = n[:, None, None]
    # Find the first receiver label inside the light cone. The common
    # optical map is an integer polynomial in units of 1/SCALE.
    arrival = np.broadcast_to(start, (len(n), 5, 5)).copy()
    for _ in range(100):
        span = (arrival - start) * (SCALE + sign * (arrival + start))
        move = span**2 < distances
        if not np.any(move):
            return arrival, arrival + model["wait"]
        arrival += move
    raise ValueError("out of range")


def check(table, start, end, pred):
    n = np.arange(start, end + 1)
    use = ~np.eye(5, dtype=bool)
    measured = np.minimum(table[n - 1][:, use], end + 1)
    low, high = [x[:, use] for x in pred]
    complete = measured <= end
    early = np.maximum(low - measured, 0) * complete
    late = np.maximum(measured - high, 0) * complete
    return dict(
        complete=int(complete.sum()),
        early=int((early > 0).sum()),
        late=int((late > 0).sum()),
        max_early=int(early.max()),
        max_late=int(late.max()),
        censored=int((~complete).sum()),
        excluded=int(np.sum((~complete) & (high <= end))),
        mean_width=float(np.mean(high - low + 1)),
    )


def compare(table, fit_row, start, end):
    n = np.arange(start, end + 1)
    blank = tuple(n[:, None, None] + np.asarray(fit_row[k]) for k in ("small", "large"))
    out = dict(previous=check(table, start, end, blank))
    for row in fit_row["models"]:
        for clock, sign in CLOCKS if row["dimension"] == 3 else CLOCKS[:1]:
            pred = predictions(row, sign, n)
            r = check(table, start, end, pred)
            if start == 1 and sign == 0 and (r["early"] or r["late"] or r["excluded"]):
                raise ValueError("uncertified static placement")
            out[f"{row['dimension']}_{clock}"] = r
    return out


def run(*roots):
    fixed = json.loads((HERE / "timing.json").read_bytes())
    data = dict(
        plan=sha256((HERE / "WAIT_PLAN.md").read_bytes()).hexdigest(),
        scale=SCALE,
        homes=list(STATIONS),
        histories={},
    )
    for k, root in zip(fixed["histories"], roots, strict=True):
        end = TRAIN if k == "818010" else TOTAL
        info, tape, digest = surveys.open_survey(root, 0)
        table = timing.arrivals(info, tape, end=end)
        del info, tape
        recorded = fixed["histories"][k]
        assert digest == recorded["manifest"]
        training = np.minimum(table[:TRAIN], TRAIN + 1)
        assert sha256(training.tobytes()).hexdigest() == recorded["table"]
        row = fit(training)
        out = dict(
            manifest=digest,
            table=sha256(table.tobytes()).hexdigest(),
            fit=row,
            training=compare(table, row, 1, TRAIN),
        )
        if end > TRAIN:
            out["later"] = compare(table, row, TRAIN + 1, TOTAL)
        data["histories"][k] = out
    return data


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
