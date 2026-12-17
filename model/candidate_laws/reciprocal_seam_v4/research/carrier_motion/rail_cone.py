"""Local causal bounds at Q, using opposite interventions instead of a first-hit speed fit."""

import json
from fractions import Fraction as F
from itertools import combinations

import sympy as sy

from .rail_motion import LABELS, prefix, read
from .rail_pool import exact
from .rail_response import HORIZON, decode
from .registration import HERE, digest


def geometry():
    import numpy as np

    pooled = read("rail_pool")
    reroot = read("rail_reroot")
    step = -exact(np.asarray(pooled["probes"])[pooled["arms"]["P"]["recovered"]]) / 2
    X = sy.Matrix(-prefix(reroot["edges"])) * step
    G = (X * X.T).applyfunc(sy.expand)
    for arm in pooled["arms"].values():
        assert [list(map(str, G.row(i))) for i in range(11)] == arm["gram"]
    return X, reroot["edges"]


def reach(X, edges, first):
    """Use both full segments to get a lower bound, and simultaneous midpoints for attainability."""
    A, J, E, F0 = [LABELS.index(u) for u in "AJEF"]
    v = X[E, :] - X[A, :]
    width2 = v.dot(v).expand()
    assert width2 == 8 * (1 + sy.sqrt(5) / 5)
    assert sy.expand((X[J, :] - X[A, :]).dot(v)) == 0
    assert X[J, :] - X[A, :] == X[F0, :] - X[E, :]
    middle = [(X[i, :] + X[j, :]) / 2 for i, j in edges]
    disjoint = []
    for i, j in combinations(range(10), 2):
        w = middle[i] - middle[j]
        d2 = sy.expand(w.dot(w))
        active = first[i, j] != 0
        assert (width2 * (1 if active else 4) - d2).is_nonnegative
        if not set(edges[i]) & set(edges[j]):
            disjoint.append(
                {
                    "sender": i,
                    "receiver": j,
                    "first": str(first[i, j]),
                    "midpoint_square": str(d2),
                }
            )
    return width2, disjoint


def make():
    r = read("rail_response")
    s = read("rail_support")
    assert (
        s["manifest_sha256"]
        == r["source"]["manifest_sha256"]
        == read("rail_pool")["source"]["manifest_sha256"]
    )
    X, edges = geometry()
    assert ["".join(LABELS[i] for i in t) for t in edges] == r["links"]
    matrices = [decode(M) for M in r["commutators"]]
    assert len(matrices) == HORIZON + 1
    width2, pairs = reach(X, edges, matrices[1])
    a, b = [r["links"].index(e) for e in ("AJ", "EF")]
    differences = {}
    for i, j in [(a, b), (b, a)]:
        obs = r["direct"][r["links"][i]]
        diff = (decode(obs["plus"]) - decode(obs["minus"]))[:, j]
        assert diff[0] == 0 and diff[1] == 1
        assert all(diff[n] != 0 for n in range(1, HORIZON + 1))
        differences[r["links"][i] + " to " + r["links"][j]] = list(map(str, diff))
    assert all(matrices[HORIZON][j, j] != 0 for j in range(10))
    # An independent clearance at raw electric mean resolution 10^-5.
    assert min(abs(F(z)) for rows in differences.values() for z in rows[1:]) > F(
        49, 1000
    )
    # Bound all ratios from rational endpoints. u is separation in material steps.
    u = F(3402603, 10**6)
    assert (width2 - sy.Rational(u) ** 2).is_positive
    demand = F(s["demand_lower"])
    cost = F(s["transport_upper"])
    mismatch = demand * u / cost
    assert mismatch > F(12916, 1000)
    extra = (HORIZON * u - 1) / (2 * (u + 1))
    assert extra > F(2591, 1000)
    return {
        "scope": "2a to 2b. Stationary rates, reproducible event offsets, local controls and a common signal cone on the flat material chart. Conditional Q test of unit conversion for the centred action. Separate Huygens test for local linear probes.",
        "source": r["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in [
                "rail_pool.json",
                "rail_response.json",
                "rail_support.json",
                "rail_reroot.json",
            ]
        },
        "links": r["links"],
        "orders": differences,
        "first_response_pairs": sum(t["first"] != "0" for t in pairs),
        "disjoint": pairs,
        "AJ_EF_segment_separation_square": str(width2),
        "max_material_step_over_cN": str(1 / sy.sqrt(width2)),
        "max_step_upper": float(1 / u),
        "Q_min_step_lower": float(demand / cost),
        "min_clock_or_action_ratio_lower": float(mismatch),
        "only_control_radius_over_cN_lower": float((mismatch - 1) / 2),
        "only_source_radius_over_cN_lower": float((demand - cost / u) / 132),
        "only_Huygens_radius_over_cN_lower": float(extra),
        "Huygens_min_ball_radius_over_cN": str(F(HORIZON, 2)),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
