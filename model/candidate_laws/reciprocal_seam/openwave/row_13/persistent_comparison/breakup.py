"""Immediate and delayed disconnection controls on the four-terminal source."""

import argparse
import json
from collections import deque
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import networkx as nx
import numpy as np

from ..weak_partner_binding.measure import (
    HOST,
    MANIFESTS,
    Calendar,
    Direct,
    H,
    Meter,
    Q,
    enrollment,
    record,
    require,
    twin,
)

HERE = Path(__file__).resolve().parent


def trial(s, c):
    probe = s.probe
    even, _ = s.filters(s.direct(next(iter(twin.words()))))
    collar = next(iter(even))[2]
    signed = {
        record(s.sites, obs[0]): (obs, k) for obs, k in even.items() if obs[2] == collar
    }
    require(len(signed) == 6, "All minority readings")
    stocks = np.array([signed[z][0][0] for z in sorted(signed)])
    weights = np.array([signed[z][1] ** 2 for z in sorted(signed)])
    require(tuple(weights) == (4, 1, 1) * 2, "Minority law")
    E = s.base + np.array([signed[z][0][1] for z in sorted(signed)], dtype=object)
    B = np.zeros((6, len(c.area)), dtype=object)
    q = np.array([[Q[x] for x in row] for row in stocks])
    support = tuple(int(site) for site in s.graph if stocks[0, site] and site != probe)
    require(set(support) == (set(s.tips) | set(s.centres)), "Carrier")
    require(np.all((stocks > 0) == (stocks[0] > 0)), "Fixed locations")

    def report(E, B):
        rows = []
        for j, (a, b) in enumerate(s.edges):
            if probe in (a, b) or bool(stocks[0, a]) == bool(stocks[0, b]):
                continue
            u, v = (a, b) if stocks[0, a] else (b, a)
            target = set(support) - {u} | {v}
            if nx.is_connected(s.graph.subgraph(target)):
                continue
            change = q[:, b] - q[:, a]
            endpoints = [
                s.data["exchange"][x[a]][x[b]][0]["changeThirds"] for x in stocks
            ]
            require(np.array_equal(change, endpoints), "Native changes")
            delta = change * (2 * E[:, j] + change - H * (B @ c.C[j]))
            vals = [F(delta[t : t + 3] @ weights[t : t + 3], 18 * 6) for t in [0, 3]]
            rows.append(((u, v), sum(vals) / 2, *vals))
        return rows

    def describe(z):
        edge, joint, neutral, positive = z
        return {
            "edge": edge,
            "joint": str(joint),
            "neutral": str(neutral),
            "positive": str(positive),
        }

    first = min(report(E, B), key=lambda x: x[1])
    # To demonstrate that the best direct route is optimal, close every
    # below-candidate prefix. Using mean work changes from the same initial
    # reference keeps the energy at the beginning of the history in the peak.
    limit = max(F(0), first[1])
    closure = []
    if limit > 0:
        # Groups of charge-equivalent colours give identical costs and
        # connectivity. An occupied upper contributes to the occupied set.
        initial = (
            tuple(support),
            q.copy(),
            np.zeros(q.shape[:1] + (len(s.edges),), dtype=int),
        )
        todo = deque([initial])
        seen = set()
        while todo:
            nodes, charges, delta = todo.popleft()
            key = (nodes, charges.tobytes(), delta.tobytes())
            if key in seen:
                continue
            seen.add(key)
            require(nx.is_connected(s.graph.subgraph(nodes)), "A cheaper disconnection")
            work = F(weights @ np.sum(delta * (2 * E + delta), axis=1), 18 * 12)
            moves = []
            for j, (a, b) in enumerate(s.edges):
                if probe in (a, b) or (a not in nodes and b not in nodes):
                    continue
                change = charges[:, b] - charges[:, a]
                if np.all(change == 0) and a in nodes and b in nodes:
                    continue
                price = work + F(
                    weights @ (change * (2 * (E[:, j] + delta[:, j]) + change)), 18 * 12
                )
                if price >= limit:
                    continue
                moves.append((a, b))
                nxt = tuple(sorted(b if u == a else a if u == b else u for u in nodes))
                q2, d2 = charges.copy(), delta.copy()
                q2[:, [a, b]] = q2[:, [b, a]]
                d2[:, j] += change
                todo.append((nxt, q2, d2))
            closure.append({"above_start": str(work), "below_limit_edges": moves})
    for _ in range(3):
        B = B - H * (E @ c.C) / c.area
        E = E + H * (B @ c.C.T)
    delayed = min(report(E, B), key=lambda x: x[1])
    return {
        "least_immediate": describe(first),
        "least_peak": str(limit),
        "closure": closure,
        "third_comparison": describe(delayed),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    g = enrollment(args.archive)
    c = Calendar(g, args.archive)
    meter = Meter(g)
    data = twin.columns(args.ldc)
    rows = {}
    for a, b in product(HOST[:2], HOST[2:]):
        s = Direct(g, meter, data, HOST, (a, b))
        out = trial(s, c)
        require((F(out["least_peak"]) > 0) == ((a, b) == (0, 9)), "Which orientation")
        rows[f"{a}-{b}"] = out
    require(F(rows["0-9"]["third_comparison"]["joint"]) < 0, "Delayed escape")
    obj = {
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": c.digest,
        "wasm_sha256": data["wasm_sha256"],
        "rows": rows,
    }
    text = json.dumps(obj, indent=2) + "\n"
    path = HERE / "breakup.json"
    if args.write:
        path.write_text(text)
    require(path.read_text() == text, "Changed result")
    print(rows["0-9"])
