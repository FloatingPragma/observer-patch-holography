"""Exact one-link and independent relocation tests on all connected nine-owner sources."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx

from ....electric import repair_terms
from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, charges, potential, prepare

ARMS = tuple("".join(k) for k in product("UD", repeat=3))


def split(graph, tips):
    for v, w in combinations(tips[1:], 2):
        left = (tips[0], v, w)
        if all(i not in graph[j] for i in left for j in set(tips) - set(left)):
            return left
    return None


def one(graph, m, pack, centres, missing):
    stocks, pairs = prepare(graph, pack, centres, missing)
    tips = [i for pair in pairs for i in pair]
    core = set(centres) | set(tips)
    shell = core | set(missing)
    exterior = [
        i for i in sorted(graph) if not stocks[i] and shell.isdisjoint(graph[i])
    ][:3]
    require(len(exterior) == 3, "Compensating colours")
    for p, i in enumerate(exterior):
        stocks[i] = p + 1
    for t in missing:
        for i in graph[t]:
            if not stocks[i]:
                stocks[i] = 4
    for c, t in zip(centres, missing, strict=True):
        stocks[c], stocks[t] = 0, 6
    q = charges(stocks)
    p = potential(m, q)
    movable = {i for i, s in enumerate(stocks) if not s} - core
    trials = []
    for a in tips:
        for b in sorted(movable):
            if nx.is_connected(graph.subgraph((core - {a}) | {b})):
                continue
            resistance = F(
                int(m.exact[a, a] + m.exact[b, b] - 2 * m.exact[a, b]), m.den
            )
            partition = split(graph, [b if i == a else i for i in tips])
            trials.append((a, b, resistance, partition))
    detachments = [(a, b) for a, b, _, _ in trials if b in graph[a]]
    exchanges = [
        (a, b)
        for a, b in sorted(graph.edges)
        if {a, b} & core and {a, b} <= core | movable
    ]
    summaries = []
    for arm in ARMS:
        post = q.copy()
        for c, t, v in zip(centres, missing, arm, strict=True):
            out = next(
                x for x in repair_terms(0, 6) if x.left == (4 if v == "U" else 5)
            )
            post[c] += out.flux
            post[t] -= out.flux
        # All seam kicks lie between a centre and a held partner. Neither
        # those seams nor any other exterior stocks enter the exchange test.
        moves = []
        for a, b in exchanges:
            d = post[b] - post[a]
            if d:
                moves.append(((d * d + 2 * d * (p[a] - p[b])) / 18, a, b))
        detach = [((1 - 2 * (p[a] - p[b])) / 18, a, b) for a, b in detachments]
        new = potential(m, post)
        daughters = [
            ((2 * (new[b] - new[a]) + r) / 18, a, b, partition)
            for a, b, r, partition in trials
            if partition is not None
        ]

        def best(batch):
            if not batch:
                return None
            cost, *rest = min(batch)
            return [str(cost), *rest]

        summaries.append([best(v) for v in (moves, detach, daughters)])
    return [centres, missing, exterior, split(graph, tips), summaries]


def count(rows):
    report = {}
    for kind, letters in (("mixed", (1, 2)), ("all_upper", (3,)), ("all_lower", (0,))):
        cases = [
            v
            for row in rows
            for arm, v in zip(ARMS, row[-1], strict=True)
            if arm.count("U") in letters
        ]
        counts = {}
        for j, key in enumerate(("exchange", "detach", "relocate")):
            counts[key] = dict(
                Counter(
                    "none"
                    if v[j] is None
                    else (
                        "lower"
                        if F(v[j][0]) < 0
                        else "tie"
                        if F(v[j][0]) == 0
                        else "higher"
                    )
                    for v in cases
                )
            )
        report[kind] = counts
    return report


def run(archive):
    g = enrollment(archive)
    m = Meter(g)
    inputs = json.loads((PARENT / "readings.json").read_bytes())
    orders = {}
    for name, pack in inputs["packings"].items():
        rows = []
        for centres in combinations(pack["centres"], 3):
            shell = set.union(*({c, *g[c]} for c in centres))
            if not nx.is_connected(g.subgraph(shell)):
                continue
            for missing in product(*(sorted(g[c]) for c in centres)):
                if nx.is_connected(g.subgraph(shell - set(missing))):
                    rows.append(one(g, m, pack, centres, missing))
        orders[name] = {
            "count": len(rows),
            "same_site_splits": sum(row[3] is not None for row in rows),
            "moves": count(rows),
            "rows": rows,
        }
    return {
        "extension_sha256": sha256((HERE / "EXTENSION.md").read_bytes()).hexdigest(),
        "release": inputs["release"],
        "level1_manifest_sha256": inputs["level1_manifest_sha256"],
        "arms": ARMS,
        "columns": [
            "centres",
            "third tips",
            "exterior",
            "same-site triplet",
            "arm tests",
        ],
        "arm_tests": ["exchange", "detach", "relocate"],
        "orders": orders,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "connected.json"
    if args.write:
        dest.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Connected cases changed")
    for name, case in result["orders"].items():
        print(name, case["count"], case["same_site_splits"], case["moves"])
