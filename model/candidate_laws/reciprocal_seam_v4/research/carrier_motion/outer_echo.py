"""Recover motion from strictly exterior readouts at one late stop.

No adjacency of faces, clock phases, tree order, quadrature, charge query,
station coordinates or pulse angle is an input to the field inversion.
The named calibration tree and one visit to each edge are supplied.
"""

import json
from cmath import phase
from collections import Counter
from functools import cache
from itertools import product

import numpy as np

from . import joint_plan as jp
from .registration import HERE, digest

RAW = HERE / "outer_returns.json"
OUTPUT = HERE / "outer_echo.json"
EDGES = ["PK", "PV", "PW", "WZ", "VX", "XT", "VH", "WY"]
NAMES = "PKVWXHYZT"
SHOTS = 2**74
DEN = 2**67
EPS = 5e-9
# Error in measured right side minus measured response times true coefficients.
ROW = 75e-9
SIZE = 22


@cache
def schedules():
    """All nonempty disjoint layers. Zeroed visits cannot see this launch."""
    out = Counter()
    for row in product(range(1, 6), repeat=8):
        a, b, c, d, e, f, g, h = row
        if (
            len({a, b, c}) != 3
            or len({b, e, g}) != 3
            or len({c, d, h}) != 3
            or e == f
            or len(set(row)) != 5
        ):
            continue
        out[
            a,
            b,
            c,
            d if c < d else 0,
            e if b < e else 0,
            f if b < e < f else 0,
            g if b < g else 0,
            h if c < h else 0,
        ] += 1
    return out


def elapsed(standard, marks):
    unit = jp.units(standard)
    x = jp.cross(marks[0])
    step = unit["passive_price"]
    radius = unit["price_radius"]
    intervals = []
    for row in marks[1:]:
        y = jp.cross(row)
        angle = phase(y / x)
        err = jp.budget(x) + jp.budget(y)
        candidates = [
            i for i in range(1, 11) if abs(angle - i * step) <= err + i * radius
        ]
        if len(candidates) != 1:
            raise ValueError("Unresolved clock mark")
        intervals.append(candidates[0])
    if intervals != [5, 10]:
        raise ValueError("Different observation window")
    return {
        "matched": intervals,
        "duration": unit["idle"],
        "turn": step,
        "error": radius,
    }


def raw_counts(p):
    x = np.array(p, dtype=object)
    if x.min() < 0 or x.max() > SHOTS:
        raise ValueError("Out-of-range count")
    return x - SHOTS // 2


def dictionary(pilots, source):
    # Rows of consecutive persistent-transfer calibrations. Changed and
    # unchanged strict controls differ by a jump of three. Its fitted
    # coefficient is the fraction on the changed branch.
    h = {k: raw_counts(v) for k, v in pilots.items()}
    move = np.stack([h[y] - h[x] for x, y in EDGES])
    prior = np.concatenate([np.zeros_like(move[:, :1]), move[:, :-1]], axis=1)
    # For stamp t, n=10−t+1. A visit coded 0 has no incident charge.
    zeros = np.zeros_like(move[:, :1])
    dwell = np.concatenate([zeros, (move - prior)[:, ::-1][:, :5]], axis=1)
    final = np.concatenate([zeros, prior[:, ::-1][:, :5]], axis=1)
    return np.stack((dwell, final)), raw_counts(source) - h["P"][5:8], h["P"][-1]


def matrix(arm, pulse, visits, cut):
    fields = arm[:, np.arange(8), list(visits)].reshape(16, -1)
    return np.column_stack([fields.T, pulse[4 - cut]])


def reject(mats, y, tolerance=75):
    # Floating point proposes witness vectors. Test every separating
    # inequality on integer counts, including the projection residual.
    a = np.array(mats, float) / DEN
    b = np.array(y, float) / DEN
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    residual = b - (u @ (((u.transpose(0, 2, 1) @ b) * (s > 1e-8))[..., None]))[..., 0]
    size = np.max(abs(residual), axis=1)
    w = (
        np.rint(residual * (1e11 / np.maximum(size, 1e-20))[:, None])
        .astype(np.int64)
        .astype(object)
    )
    norm = np.abs(w).sum(axis=1)
    z = np.abs(w @ y) - np.abs((w[:, None, :] @ mats)[:, 0, :]).sum(axis=1)
    # Each current, occupancy integral and strict fraction has modulus <=1.
    keep = z * 10**9 <= tolerance * DEN * norm
    gaps = np.array(z / np.maximum(1, norm), float) / DEN
    return np.array(keep, bool), gaps


def fit(m, y):
    # Round the numerical left inverse, then verify on exact integers.
    scale = 10**10
    a = m[:SIZE]
    left = (
        np.rint(np.linalg.pinv(np.array(a, float) / DEN) * scale)
        .astype(np.int64)
        .astype(object)
    )
    eye = np.eye(17, dtype=np.int64).astype(object)
    defect = np.abs(eye * int(scale * DEN) - left @ a).sum(axis=1)
    norm = np.abs(left).sum(axis=1)
    radius = np.array(defect / (scale * DEN) + norm * ROW / scale, float) + 1e-12
    coeff = np.array((left @ y[:SIZE]) / (scale * DEN), float)
    defect0 = max(defect) / (scale * DEN)
    condition = max(norm) / scale
    if defect0 + 4 * EPS * 17 * condition >= 1:
        raise ValueError("Unresolved inverse")
    assert min(coeff + radius) >= 0 and max(coeff - radius) <= 1
    assert sum(coeff[:8] - radius[:8]) <= 1.04 and sum(coeff[8:16] - radius[8:16]) <= 3
    test = np.array(m, float) / DEN
    forecast = test @ coeff
    residual = abs(forecast - np.array(y, float) / DEN)
    allowance = abs(test) @ radius + ROW
    assert np.all(residual <= allowance)
    return {
        "inverse_norm": condition,
        "residual_norm": defect0,
        "rank_bound": defect0 + 4 * EPS * 17 * condition,
        "integrated": dict(zip(EDGES, coeff[:8], strict=True)),
        "crossed": dict(zip(EDGES, coeff[8:16], strict=True)),
        "fraction": coeff[16],
        "radius": radius.tolist(),
        "fit_error": max(residual[:SIZE]),
        "reserve": forecast[SIZE:].tolist(),
        "reserve_error": max(residual[SIZE:]),
        "reserve_allowance": allowance[SIZE:].tolist(),
    }


def sweep(cal, sig):
    arm, pulse, base = cal
    y = raw_counts(sig) - base
    choices = schedules()
    visits = np.array(list(choices))
    # Prepare the three source ages for every reachable pattern.
    active = arm[:, :, :, :SIZE][:, np.arange(8)[None, :], visits]
    columns = active.transpose(1, 3, 0, 2).reshape(len(visits), SIZE, 16)
    accept = []
    best = []
    for cut in (2, 3, 4):
        h = np.broadcast_to(pulse[4 - cut, :SIZE], (len(visits), SIZE))
        keep, gaps = reject(np.concatenate((columns, h[:, :, None]), axis=2), y[:SIZE])
        accept.extend((tuple(map(int, visits[i])), cut) for i in np.flatnonzero(keep))
        if (~keep).any():
            k = int(np.argmin(np.where(keep, np.inf, gaps)))
            best.append((float(gaps[k]), list(map(int, visits[k])), cut))
    if len(accept) != 1 or choices[accept[0][0]] != 1:
        raise ValueError(f"Unresolved order: {len(accept)} surviving readings")
    order, cut = accept[0]
    m = matrix(arm, pulse, order, cut)
    sol = fit(m, y)
    return {
        "visits": dict(zip(EDGES, order, strict=True)),
        "source_cut": cut,
        "least_rejected": list(min(best)),
        **sol,
    }


def history(result):
    stamps = result["visits"]
    x = result["crossed"]
    prob = dict.fromkeys(NAMES, 0.0)
    prob["P"] = 1.0
    radius = dict.fromkeys(NAMES, 0.0)
    path = [prob.copy()]
    intervals = [radius.copy()]
    for k in range(1, 6):
        for i, e in enumerate(EDGES):
            if stamps[e] != k:
                continue
            a, b = e
            r = result["radius"][8 + i]
            assert abs(prob[b]) < 1e-9 and prob[a] + radius[a] >= x[e] - r and x[e] > r
            prob[a] -= x[e]
            prob[b] += x[e]
            radius[a] += r
            radius[b] += r
        path.append(prob.copy())
        intervals.append(radius.copy())
    return {"probabilities": path, "errors": intervals}


def survey(standard, pilots, source, reports):
    prepared = dictionary(pilots, source)
    answers = []
    for report in reports:
        clock = elapsed(standard, report["marks"])
        sol = sweep(prepared, report["late"])
        answers.append({"clock": clock, **sol, **history(sol)})
    return answers


def make():
    raw = json.loads(RAW.read_bytes())
    assert raw["band"] == 64 and raw["trials"] == SHOTS
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(RAW),
        "order_count": sum(schedules().values()),
        "patterns": len(schedules()),
        "surveys": {k: survey(**s) for k, s in raw["surveys"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
