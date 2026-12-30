"""Discover rational clock constraints; read.py verifies them without optimization software."""

from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "system.py"))
OPT = D["OPT"]
LP = run_path(str(OPT["HERE"] / "solve.py"))["linear_program"]


def optimize_span(edges, first, last):
    nodes = {
        n: i
        for i, n in enumerate(dict.fromkeys(n for a, b, *_ in edges for n in (a, b)))
    }
    size = len(nodes)
    ri = []
    ci = []
    coef = []
    rhs = []
    for i, (a, b, w, _) in enumerate(edges):
        for j, v in (
            (nodes[a], 1),
            (nodes[b], -1),
            *((size + k, val) for k, val in enumerate(w[1:])),
        ):
            if v:
                ri.append(i)
                ci.append(j)
                coef.append(float(v))
        rhs.append(-float(w[0]))
    arr = coo_matrix((coef, (ri, ci)), shape=(len(edges), size + 4)).tocsr()
    c = np.zeros(size + 4)
    c[nodes[first]] = 1
    c[nodes[last]] = -1
    val = linprog(
        c, A_ub=arr, b_ub=rhs, bounds=[(None, None)] * (size + 4), method="highs"
    )
    assert val.success, val.message
    return {
        "bound": str(F(-float(val.fun)).limit_denominator(10**6)),
        "dual": [
            [n, str(F(float(-v)).limit_denominator(10**6))]
            for n, v in enumerate(val.ineqlin.marginals)
            if v < -1e-9
        ],
    }


def build():
    edges, f = D["read"](clock="original")
    base = OPT["clock_order_only"](edges)
    common = OPT["band"](edges, F(997, 1000), F(998, 1000))
    output = {}
    for label, e in (("order", base), ("reciprocal", common)):
        cert = {"S": optimize_span(e, f[0], f[3]), "W": optimize_span(e, f[1], f[2])}
        for i in (1, 2):
            for sg in (-1, 1):
                c = LP(e, (i, sg))
                cert[f"p{i}/{sg}"] = c
        if label == "order":
            # For a projected axis the closed optima are witnessed directly
            # by the other period found on the exact optimal feasible face.
            for i in (1, 2):
                for sg in (-1, 1):
                    c = cert[f"p{i}/{sg}"]
                    v = F(c["value"])
                    close = [(a, b, w, False) for a, b, w, _ in base]
                    w = list(D["term"](i, 1))
                    w[0] = -v
                    close.extend(
                        [
                            (D["ROOT"], D["ROOT"], tuple(w), False),
                            (D["ROOT"], D["ROOT"], tuple(-x for x in w), False),
                        ]
                    )
                    c["limit"] = LP(close)
        output[label] = cert
        print(
            label,
            {k: r.get("bound", r.get("value")) for k, r in cert.items()},
            flush=True,
        )
    for label, es in (
        ("forward", D["forward_only"](edges, f)),
        ("independent reciprocal", edges),
    ):
        output[label] = {"S": optimize_span(es, f[0], f[3])}
    for clock in ("doors", "thirds"):
        full, pts = D["read"](clock=clock)
        es = D["fixed_example"](full, pts)
        output[clock] = {
            "later": optimize_span(es, pts[1], pts[2]),
            "earlier": optimize_span(es, pts[2], pts[1]),
        }
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing certificate.")
    output = build()
    path = HERE / "certificate.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(output, f, separators=(",", ":"))
            f.write("\n")
    assert json.loads(path.read_text()).keys() == output.keys()
