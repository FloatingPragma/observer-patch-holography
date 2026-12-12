"""Exact mean static work of unresolved neutral triples on the enrolled sphere."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path

import networkx as nx
import numpy as np

from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require

HERE = Path(__file__).resolve().parent
SCALE = 10**8
RULES = {
    "even": ((4, 1, 1), (2, 8, 1, 0, 108), F(58, 100)),
    "equal": ((1, 1, 1), (9, 9, 1, 1, 162), F(61, 100)),
}


def triples(m):
    G = m.exact
    r = G.diagonal()[:, None] + G.diagonal()[None, :] - 2 * G
    require(
        (r == r.T).all() and min(map(int, r[~np.eye(m.n, dtype=bool)])) > 0,
        "Resistance signs",
    )
    R = np.array((r * SCALE) // m.den, dtype=np.int64)
    require(int(R.max()) * 500 < 2**63, "Integer range")
    # Check the triangle inequality with a one-integer enclosure for rounded legs.
    for v in range(m.n):
        require(
            np.all(R <= R[v, None, :] + R[v, :, None] + 1),
            "Triangle inequality enclosure",
        )
    tr = np.array(list(combinations(range(m.n), 3)), dtype=int)
    a, b, c = tr.T
    val = R[a, b] + R[a, c] + R[b, c]
    rank = np.argsort(val, kind="stable")
    return r, R, tr[rank], val[rank]


def price(r, den, t, rule):
    a, b, c = t
    u, v, s, h, z = rule

    def edge(x):
        return sum(int(r[i, j]) for i, j in combinations(x, 2))

    def cross(x, y):
        return sum(int(r[i, j]) for i, j in product(x, y))

    return F(
        u * edge(a)
        + v * (edge(b) + edge(c))
        + s * (cross(a, b) + cross(a, c))
        + h * cross(b, c),
        z * den,
    )


def search(g, m, data, rule, cap):
    # Group A is distinguished by the 4,1,1 herald, and first by rank under 1,1,1.
    r, R, tr, val = data
    u, v, s, h, z = rule
    require(s == 1 and u > 0 and v > 0 and h in (0, 1), "Positive bounds")
    T = int(cap * z * SCALE)
    rmin = int(R[~np.eye(m.n, dtype=bool)].min())
    low = 9 * rmin
    # Every B outside A contributes at least 3(r(A)-3)/2 to its cross sum.
    # The triangle check permits a loss of one unit per vertex pair of A.
    amin = (T - 2 * v * int(val[0]) - h * low + 9) // (u + 3)
    if h:
        amin = min(amin, (T - 3 * low) // (3 * u))
    na = int(np.searchsorted(val, amin, side="right"))
    bcmax = (T - u * int(val[0]) - v * int(val[0]) - (2 + h) * low) // v
    nb = int(np.searchsorted(val, bcmax, side="right"))
    candidates = tr[:nb]
    active = checked = leaves = 0
    winners = {False: None, True: None}
    for i in range(na):
        a = tr[i]
        bound = T - u * int(val[i]) - h * low
        lower = v * int(val[max(0, i * h)]) + low
        end = min(
            nb, int(np.searchsorted(val, (bound - lower - low) // v, side="right"))
        )
        if end <= i * h:
            continue
        # Sum from each vertex into A, and mask out repeated owners exactly.
        cross = R[a].sum(axis=0)
        cross[a] = T + 1
        pool = candidates[:end]
        score = v * val[:end] + cross[pool].sum(axis=1)
        idx = np.flatnonzero(score <= bound - lower)
        if h:
            idx = idx[idx > i]
        if len(idx) < 2:
            continue
        order = idx[np.argsort(score[idx], kind="stable")]
        y = score[order]
        if y[0] + y[1] > bound:
            continue
        active += 1
        for j in range(len(order) - 1):
            stop = int(np.searchsorted(y, bound - y[j], side="right"))
            if stop <= j + 1:
                break
            checked += 1
            b = tr[order[j]]
            cc = tr[order[j + 1 : stop]]
            add = h * R[b].sum(axis=0)
            add[b] = T + 1
            costs = u * val[i] + y[j] + y[j + 1 : stop] + add[cc].sum(axis=1)
            for k in np.flatnonzero(costs <= T):
                leaves += 1
                t = tuple(tuple(map(int, x)) for x in (a, b, cc[k]))
                cost = price(r, m.den, t, rule)
                require(F(int(costs[k]), z * SCALE) <= cost, "Safe lower bound")
                if cost > cap:
                    continue
                flag = nx.is_connected(g.subgraph(sum(t, ())))
                if winners[flag] is None or (cost, t) < winners[flag]:
                    winners[flag] = (cost, t)
    require(all(winners.values()), "Both minima attained at or below cutoff")
    return {
        "cutoff": str(cap),
        "triples": len(tr),
        "root_candidates": na,
        "secondary_candidates": nb,
        "feasible_roots_before_BC_check": active,
        "pair_extensions": checked,
        "complete_tests": leaves,
    }, winners


HOSTS = {
    "even": (36, 39, 10, 78, 9, 37, 13, 74, 33, 7),
    "equal": (6, 20, 9, 10, 11, 36, 37, 39, 78, 7),
}


def labels():
    """One row per triple of weak positions and minority assignment in order A, B, C."""
    terms = []
    for p in product(range(3), repeat=3):
        for i in range(3):
            q = [1] * 9
            for j, offset in enumerate(p):
                q[3 * j + offset] = 0 if i == j else -3
            terms.append(q)
    return np.array(terms, dtype=object)


def moments(weights, rule):
    q = labels()
    w = np.tile(weights, 27)
    u, v, s, h, z = rule
    require(len(q) == 81 and np.all(q.sum(axis=1) == 0), "Balanced inventory")
    matrix = (q.T * w) @ q
    for x, y in combinations(range(9), 2):
        i, j = x // 3, y // 3
        c = (u if i == 0 else v) if i == j else (s if i == 0 else h)
        require(-matrix[x, y] * z == 18 * int(sum(w)) * c, "Off-diagonal moments")
    return q, w


def direct(g, m, t, q, w, expected):
    """Confirm every extremal field on all faces and the three aperture cuts."""
    sites = sum(t, ())
    edges = sorted(g.edges())
    a, b = map(list, zip(*edges, strict=True))
    v = q @ m.exact[list(sites), :]
    d = v[:, a] - v[:, b]
    facing = np.zeros(v.shape, dtype=object)
    for i, (x, y) in enumerate(edges):
        facing[:, x] += d[:, i]
        facing[:, y] -= d[:, i]
    require(
        np.array_equal(facing[:, sites], m.den * q)
        and not np.any(facing[:, list(set(g).difference(sites))]),
        "Outward currents",
    )
    groups = facing[:, sites].reshape(81, 3, 3).sum(axis=2)
    require(
        all(
            tuple(row) == tuple(m.den * (2 if k % 3 == j else -1) for j in range(3))
            for k, row in enumerate(groups)
        ),
        "Triple cuts",
    )
    cost = (d * d).sum(axis=1)
    den = 18 * m.den**2
    actual = F(int(cost @ w), den * int(sum(w)))
    require(actual == expected, "Quadratic work from the signed readings")
    comps = sorted(sorted(row) for row in nx.connected_components(g.subgraph(sites)))
    result = {
        "groups": t,
        "components": comps,
        "mean": str(actual),
        "mean_decimal": round(float(actual), 12),
        "current_numerator_sha256": sha256(
            json.dumps(d.tolist(), separators=(",", ":")).encode()
        ).hexdigest(),
        "current_denominator": m.den,
        "conditioned_on_upper": [
            str(F(int(sum(cost[j::3])), den * 27)) for j in range(3)
        ],
        "range": [str(F(int(x), den)) for x in (min(cost), max(cost))],
    }
    return result, cost, den


def correlated(cost, den, w):
    """All three weak positions use one trit, independently of the upper group."""
    grid = (cost * w).reshape(3, 3, 3, 3)
    n = sum(w) // 9
    plain = F(int(cost @ w), int(sum(w)) * den)
    rows = [
        (F(int(grid[(0, 1, 2), u, v].sum()), int(n) * den), u, v)
        for u, v in product(permutations(range(3)), repeat=2)
    ]
    price, u, v = min(rows)
    require(
        sum(x for x, _, _ in rows) / 36 == plain,
        "Mixture over all correlating permutations",
    )
    return {
        "weak_offsets": [[x, u[x], v[x]] for x in range(3)],
        "mean": str(price),
        "decimal": round(float(price), 12),
    }


def minority(g, m, source, q, w):
    """An observed regional assignment can select a cheaper separated endpoint."""
    costs = []
    details = []
    for j in range(3):
        sub = q[j::3]

        def cost(sites, sub=sub):
            z = m.exact[np.ix_(sites, sites)]
            return F(int(((sub @ z) * sub).sum()), 18 * 27 * m.den)

        old = cost(source[:9])
        trials = []
        for i in range(9):
            for u in sorted(set(g) - set(source)):
                sites = source[:i] + (u,) + source[i + 1 : 9]
                if not nx.is_connected(g.subgraph(sites)):
                    trials.append((cost(sites) - old, source[i], u))
        difference, a, b = min(trials)
        costs.append(difference)
        details.append([a, b, str(difference)])
    delta = sum(v * int(x) for v, x in zip(costs, w[:3], strict=True)) / int(sum(w[:3]))
    return {
        "moves_by_upper": [*details],
        "mean_change": str(delta),
        "decimal": round(float(delta), 12),
    }


def run(archive):
    g = enrollment(archive)
    require(len(g) == 80 and len(g.edges) == 105, "Enrollment")
    m = Meter(g)
    data = triples(m)
    rmax = F(int(data[0].max()), m.den)
    records = {}
    for name, (weights, rule, cap) in RULES.items():
        q, w = moments(weights, rule)
        stat, winners = search(g, m, data, rule, cap)
        floor, split = winners[False]
        goal, gr = winners[True]
        require(floor > goal, "No gap")
        host = HOSTS[name]
        require(
            len(set(host)) == 10 and nx.is_connected(g.subgraph(host[:9])),
            "Connected source",
        )
        triples_host = tuple(host[j : j + 3] for j in range(0, 9, 3))
        require(
            price(data[0], m.den, triples_host, rule) == goal,
            "Chosen host at the connected minimum",
        )
        require(
            {frozenset(t) for t in triples_host} == {frozenset(t) for t in gr},
            "Source groups",
        )
        origin, _, _ = direct(g, m, triples_host, q, w, goal)
        broken, cost, den = direct(g, m, split, q, w, floor)
        ctl = correlated(cost, den, w)
        require(F(ctl["mean"]) < goal, "Position correlation control")
        relax = minority(g, m, host, q, w)
        slack = 2 * rmax / 1000
        require(goal + slack < floor, "Pair moment tolerance")
        records[name] = {
            "weights": weights,
            "resistance_coefficients": rule,
            "placements_before_symmetries": comb(80, 3) * comb(77, 3) * comb(74, 3),
            "probe_choices": 71,
            "search": stat,
            "source": host,
            "connected": origin,
            "disconnected": broken,
            "source_work": str(goal),
            "minimum_work": str(floor),
            "difference": str(floor - goal),
            "decimal": [round(float(x), 12) for x in (goal, floor, floor - goal)],
            "gap_after_pair_error_0.001": str(floor - goal - slack),
            "correlated_disconnected": ctl,
            "upper_resolved": relax,
        }
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "owners": len(g),
        "seams": len(g.edges),
        "round_down": SCALE,
        "max_resistance": str(rmax),
        **records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = json.loads(json.dumps(run(args.archive)))
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(obj, indent=2) + "\n")
    else:
        require(obj == json.loads(path.read_text()), "Changed placement comparison")
    for name in RULES:
        row = obj[name]
        print(
            name, row["decimal"], row["upper_resolved"], row["correlated_disconnected"]
        )
