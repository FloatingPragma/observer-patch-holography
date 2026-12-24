"""Sharp stationary period intervals between the two receivers. Integer certificates."""

from fractions import Fraction
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path

from ...unison_loom import reader
from . import records as rec, cones

HERE = rec.HERE
SCALE = 10**10


def system(mesh, T):
    a, b = cones.paths(mesh)
    i, j = [np.tile(k[a != b], 2) for k in (a, b)]
    t = np.repeat([1, T], len(i) // 2)
    n = mesh.n
    row = np.tile(np.arange(len(i)), 4)
    col = np.concatenate((i, j, n + i, n + j))
    coeff = np.concatenate((np.ones_like(i), -np.ones_like(i), t - 1, -t))
    return (
        coo_matrix((coeff, (row, col)), shape=(len(t), 2 * n), dtype=np.int64).tocsr(),
        i,
        j,
        t,
    )


def solve(mesh, T, num, den):
    A, i, j, t = system(mesh, T)
    n = mesh.n
    c = np.zeros(2 * n)
    c[n + num] = -1
    bounds = [(None, None)] * (2 * n)
    bounds[den] = (0.0, 0.0)
    bounds[den + n] = (1.0, 1.0)
    sol = linprog(
        c,
        A_ub=A,
        b_ub=np.zeros(len(i)),
        bounds=bounds,
        method="highs-ds",
        options={
            "dual_feasibility_tolerance": 1.0e-10,
            "primal_feasibility_tolerance": 1.0e-10,
        },
    )
    if not sol.success:
        raise ValueError(sol.message)
    # Round down to strict feasibility by increasing all periods equally.
    x = np.rint(SCALE * sol.x).astype(np.int64)
    x[n:] += max(0, int((A @ x).max())) + 2
    y = np.rint(SCALE * np.maximum(-sol.ineqlin.marginals, 0)).astype(np.int64)
    summary = dict(
        numerator=num,
        denominator=den,
        witness=x.tolist(),
        weights=[
            [int(i[e]), int(j[e]), int(t[e]), int(y[e])] for e in np.flatnonzero(y)
        ],
    )
    return dict(**summary, **verify(mesh, T, summary))


def verify(mesh, T, summary):
    """No optimizer. Bound the complete rounded dual residual in exact arithmetic."""
    A, i, j, t = system(mesh, T)
    n = mesh.n
    x = np.array(summary["witness"], np.int64)
    num, den = summary["numerator"], summary["denominator"]
    if T <= 2 or min(x[n:]) <= 0 or max(abs(x)) > 10**13 or T > 1000 or max(A @ x) >= 0:
        raise ArithmeticError("not a strict schedule")
    lower = Fraction(int(x[n + num]), int(x[n + den]))
    relation = set(zip(i, j, t))
    # Sum the tagged constraints in Python integers.
    coeff = [0] * (2 * n)
    for u, v, k, w in summary["weights"]:
        if (u, v, k) not in relation or w <= 0:
            raise ArithmeticError(("invalid dual row", u, v, k, w))
        coeff[u] += w
        coeff[v] -= w
        coeff[n + u] += (k - 1) * w
        coeff[n + v] -= k * w
    # Fix o_den=0 and P_den=1. By adjacent links P_v <= q^d and
    # |o_v| <= d q^d at graph distance d from den.
    graph = coo_matrix((np.ones(len(mesh.pair)), mesh.pair.T), shape=(n, n)).tocsr()
    dist = shortest_path(graph, directed=False, unweighted=True, indices=den).astype(
        int
    )
    q = Fraction(T, T - 2)
    remainder = Fraction()
    for u, d in enumerate(dist.tolist()):
        cost = d * abs(coeff[u])
        if u != den:
            cost += abs(coeff[u + n] - SCALE * int(u == num))
        remainder += cost * q**d
    upper = (remainder - coeff[n + den]) / SCALE
    if not lower < upper < lower + Fraction(1, 10**6):
        raise ArithmeticError((lower, upper))
    return dict(
        low=str(lower),
        high=str(upper),
        ratio=float(lower),
        width=float(upper - lower),
        rounded_error=float(remainder / SCALE),
    )


def weak_and_strong(mesh, T, limit):
    # Assign area radii between R and 2R with home 133 inside, 298 outside.
    # Trial compactness x = 2 mu/R. d_tau = sqrt(1-x R/r) dt.
    r = 1 + np.arange(mesh.n) / (mesh.n - 1.0)
    r[133], r[298] = 1.0, 2.0
    rows = []
    for x in (0.0, 0.04, 0.05):
        P = 1 / np.sqrt(1 - x / r)
        ratio = P[133] / P[298]
        # Center each active span at zero, an arbitrary epoch for the witness.
        overlap = (T * P.min() - (T - 2) * P.max()) / 2
        item = dict(compactness=x, ratio=ratio, overlap=overlap)
        if ratio < limit:
            step = overlap / (2 * len(mesh.visits))
            slack = cones.schedule(mesh, np.tile(P, (T, 1)), -P * T / 2, step)
            if slack <= 0:
                raise ArithmeticError("schedule")
            item.update(duration=step, slack=slack)
        rows.append(item)
    return rows


def report():
    records = json.loads((HERE / "records.json").read_bytes())["cases"]
    rows = {}
    for key, info, tape, _, _ in rec.receipts():
        m, T = reader.layout(info), info["passes"]
        a, b = [solve(m, T, i, j) for i, j in ((0, 319), (319, 0))]
        row = rows[key] = dict(writes=T, forward=a, reverse=b)
        if key == "L2-111093":
            if list(rec.record(info, tape)["witness"]) != records[key]["witness"]:
                raise ValueError("wrong record")
            gap, u, v, kind, end, start = records[key]["witness"]
            if (u, v, kind, end, start) != (133, 298, -1, T, 1):
                raise ValueError("missed vacancy pair")
            limit = Fraction(gap + 1, gap - 1)
            compactness = 2 * (limit**2 - 1) / (2 * limit**2 - 1)
            row.update(
                static_examples=weak_and_strong(m, T, float(limit)),
                limit=str(limit),
                compactness_limit=str(compactness),
            )
        print(key, round(a["ratio"], 6), round(b["ratio"], 6), a["width"], flush=True)
    return dict(manifests=rec.PINS, results=rows)


if __name__ == "__main__":
    (HERE / "exterior.json").write_text(
        json.dumps(report(), allow_nan=False, separators=(",", ":")) + "\n"
    )
