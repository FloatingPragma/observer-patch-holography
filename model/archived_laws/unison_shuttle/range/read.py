"""Causal range bounds for every origin, without assigning a global time to a cut."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.sparse import csr_matrix

from .. import records
from ..current.read import layers
from ..cycles.paths import arrangements

HERE = Path(__file__).parent
ROOT = HERE.parent / "quiet" / "sample"
PIN = "29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b"


def passes(info, tape):
    mesh, left, right, u, _, x = arrangements(info, tape["lab"])
    moved = u != x
    visits = [layers(mesh, left[t], right[t]) for t in range(len(moved))]
    return mesh.pair, visits, moved


def reach(pair, visits, moved, only_moves=False):
    # Arrays indexed by local write, station, reference clock.
    n = int(pair.max() + 1)
    T = len(visits)
    if T >= 30000:
        raise ValueError("needs larger sentinel")
    past = np.full((T + 1, n, n), -30000, dtype=np.int16)
    future = np.full_like(past, 30000)
    np.fill_diagonal(past[0], 0)
    np.fill_diagonal(future[T], T)
    for t in range(T):
        p = past[t + 1]
        p[:] = past[t]
        for e in visits[t]:
            if only_moves:
                e = e[moved[t, e]]
            i, j = pair[e].T
            p[i] = p[j] = np.maximum(p[i], p[j])
        np.fill_diagonal(p, t + 1)
    for t in reversed(range(T)):
        f = future[t]
        f[:] = future[t + 1]
        for e in reversed(visits[t]):
            if only_moves:
                e = e[moved[t, e]]
            i, j = pair[e].T
            f[i] = f[j] = np.minimum(f[i], f[j])
        np.fill_diagonal(f, t)
    return past, future


def envelope(past, future, labels, ok):
    # One or more events can bound the same station position.
    # Take the best bound for each station, then cover all stations.
    result = np.full(len(labels), -1, int)
    if ok.any():
        t = labels[ok].astype(np.int32)
        radius = np.full((len(labels), len(t)), 60000, dtype=int)
        for p, f in zip(past, future, strict=True):
            radius = np.minimum(radius, np.maximum(t - p[:, ok], f[:, ok] - t))
        result[ok] = radius.max(axis=0)
        if np.any(result[ok] >= 30000):
            raise ValueError("station without return between two dated events")
    return result


def bound(start, end, r, s):
    result = dict(first=int(start), last=int(end))
    if start >= end:
        return result
    d = int(end - start)
    r, s = int(r), int(s)
    # Time-averaged spatial trace fraction, first triangular then uniform.
    triangular = 2 * (r * r + s * s) / (d * d)
    uniform = (r + s) / d
    extra = max(0, (d - r - s) / 2)
    # Integrated moments and causal energy flow give
    # (d-s)^2 E_inside(end) <= I(start) for traceless stress and d > s.
    lower = 1 - (r / (d - s)) ** 2 if d > r + s else 0.0
    return dict(
        **result,
        span=d,
        r=r,
        s=s,
        triangular=triangular,
        uniform=uniform,
        extra_radius=float(extra),
        outside=lower,
    )


def bounds(past, future):
    lo = future[0].max(axis=0).astype(int)
    hi = past[-1].min(axis=0).astype(int)
    good = lo < hi
    a = envelope(past, future, lo, good)
    b = envelope(past, future, hi, good)
    return [
        bound(i, j, r, s)
        if i > -30000 and j > -30000 and i < 30000 and j < 30000
        else None
        for i, j, r, s in zip(lo, hi, a, b, strict=True)
    ]


def commitments(info):
    n = len(info["neighbors"])
    g = csr_matrix(
        (
            np.ones(3 * n),
            (np.repeat(np.arange(n), 3), np.array(info["neighbors"]).ravel()),
        ),
        shape=(n, n),
    )
    eccentricity = shortest_path(g, unweighted=True).max(axis=1).astype(int)
    return [
        bound(d, info["passes"] - d, d, d) if info["passes"] >= d else None
        for d in eccentricity
    ]


def summarize(rows):
    valid = [r for r in rows if r and "span" in r]
    summary = dict(
        clocks=len(rows),
        valid=len(valid),
        fail_moment=sum(r["triangular"] < 1 for r in valid),
        fail_causal=sum(r["uniform"] < 1 for r in valid),
    )
    for key in ("span", "r", "s", "triangular", "uniform", "extra_radius", "outside"):
        if valid:
            values = [r[key] for r in valid]
            summary[key] = [min(values), max(values)]
    return summary


def run():
    if records.booking.digest(ROOT / "manifest.json") != PIN:
        raise ValueError("unknown release")
    table = {}
    for name, info, tape in records.cases(ROOT):
        pair, v, m = passes(info, tape)
        case = dict(writes=len(v))
        for k in ("all", "versions", "moves"):
            rows = (
                commitments(info)
                if k == "versions"
                else bounds(*reach(pair, v, m, k == "moves"))
            )
            case[k] = dict(summary=summarize(rows), origins=rows)
        table[name] = case
    if len(table) != 12:
        raise ValueError("missing histories")
    return dict(manifest=PIN, cases=table)


if __name__ == "__main__":
    data = run()
    (HERE / "bounds.json").write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    )
    for name, row in data["cases"].items():
        print(
            name,
            row["writes"],
            *[
                tuple(
                    row[k]["summary"][v]
                    for v in ("valid", "fail_moment", "fail_causal")
                )
                for k in ("all", "versions", "moves")
            ],
            row["all"]["origins"][0],
        )
