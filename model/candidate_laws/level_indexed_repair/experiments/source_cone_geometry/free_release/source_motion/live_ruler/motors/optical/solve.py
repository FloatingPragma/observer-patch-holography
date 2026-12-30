"""Discover sparse bound certificates and feasible calibrations for the exact reader."""

from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))


def linear_program(edges, objective=None):
    nodes = {
        s: i
        for i, s in enumerate(dict.fromkeys(s for a, b, *_ in edges for s in (a, b)))
    }
    start = len(nodes)
    eps = start + 4
    indices = []
    columns = []
    data = []
    limits = []

    def entry(i, j, v):
        if v:
            indices.append(i)
            columns.append(j)
            data.append(float(v))

    for i, (a, b, w, strict) in enumerate(edges):
        entry(i, nodes[a], 1)
        entry(i, nodes[b], -1)
        for j, v in enumerate(w[1:]):
            entry(i, start + j, v)
        if strict:
            entry(i, eps, 1)
        limits.append(float(-w[0]))
    matrix = coo_matrix((data, (indices, columns)), shape=(len(edges), eps + 1)).tocsr()
    c = np.zeros(eps + 1)
    bounds = [(None, None)] * (eps + 1)
    if objective:
        axis, sign = objective
        c[start + axis - 1] = -sign
        bounds[eps] = (0, 0)
    else:
        c[eps] = -1
        bounds[eps] = (0, 1)
    res = linprog(c, A_ub=matrix, b_ub=limits, bounds=bounds, method="highs")
    assert res.success, res.message
    if objective:
        pairs = [
            [i, str(F(float(-x)).limit_denominator(10**6))]
            for i, x in enumerate(res.ineqlin.marginals)
            if x < -1e-9
        ]
        v = M["check_bound"](edges, pairs, axis, sign)
        return dict(value=str(v), dual=pairs)
    assert res.x[eps] > 1e-8
    p = [F(float(v)).limit_denominator(10**7) for v in res.x[start:eps]]
    M["verify_dates"](edges, p)
    return list(map(str, p))


def measure():
    edges, _, prices = M["inputs"]()
    ratio = prices[1] / prices[0]
    lo, hi = F(997, 1000), F(998, 1000)
    assert lo**2 < ratio < hi**2
    all_edges = M["band"](edges, lo, hi)
    res = {"ratio_enclosure": list(map(str, (lo, hi))), "bounds": {}}
    for ax in range(1, 5):
        for sign in (-1, 1):
            v = linear_program(all_edges, (ax, sign))
            print(ax, sign, v["value"], flush=True)
            res["bounds"][f"{ax}/{sign}"] = v
    for label, system, axes in (
        ("order", M["clock_order_only"](edges), (1,)),
        ("reciprocal", edges, (1, 2)),
    ):
        res[label] = {
            f"{ax}/{sg}": linear_program(system, (ax, sg))
            for ax in axes
            for sg in (-1, 1)
        }
    res["limits"] = {
        str(t): [linear_program(M["limiting_system"](edges, q, t)) for q in (lo, hi)]
        for t in (F(0), F(1, 2))
    }
    return res


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a new certificate.")
    out = measure()
    path = HERE / "calibration.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(out, f, separators=(",", ":"))
            f.write("\n")
    # Optima agree across solver versions even if different dual vertices are used.
    saved = json.loads(path.read_text())
    assert {k: v["value"] for k, v in saved["bounds"].items()} == {
        k: v["value"] for k, v in out["bounds"].items()
    }
