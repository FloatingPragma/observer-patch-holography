"""Minimum number of sharp charge readings for a guided colour exit."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from . import join
from .measure import (
    END,
    HERE,
    MANIFESTS,
    NEUTRAL,
    Meter,
    enrollment,
    native_columns,
    require,
    template,
)


def sector(graph, meter, receipt):
    s = receipt["charge"]
    sites = (NEUTRAL, END)[s]
    core = set(sites[:9])
    q = template()
    if not s:
        q = np.where(q == 1, 1, -3 - q)
    n = len(q)
    require(
        list(sites) == receipt["layout"]
        and n == len(set(map(tuple, q))) == 81
        and not np.any(q.sum(axis=1))
        and nx.is_connected(graph.subgraph(core)),
        "Prepared arm and prior",
    )
    grad = q @ meter.exact[list(sites)]
    den = meter.den
    require(
        F(int((grad[:, sites] * q).sum()), 18 * den * n)
        == F(receipt["minimum_gradient"]),
        "Same field work",
    )
    radius = F(receipt["uniform_residual_upper"])
    # One common integer denominator for every shift, history and decision.
    unit = 18 * den * radius.denominator
    fields = np.zeros((n, len(graph)), dtype=int)
    fields[:, sites] = q
    exits, inside, prices = [], [], {}
    for a, b in sorted(graph.edges):
        if a in core and b in core and sites.index(a) // 3 == sites.index(b) // 3:
            inside.append((a, b))
        elif (a in core) != (b in core) and sites[9] not in (a, b):
            if b in core:
                a, b = b, a
            if nx.is_connected(graph.subgraph(core ^ {a, b})):
                continue
            exits.append((a, b))
        else:
            continue
        d = (fields[:, b] - fields[:, a]).astype(object)
        base = d * (d * den + 2 * (grad[:, a] - grad[:, b])) * radius.denominator
        err = abs(d) * (2 * den * radius.numerator)
        prices[a, b] = np.stack((base - err, base + err), axis=1)
    # An in-group exchange is optional. It cannot touch the exit.
    actions = [(a,) for a in exits] + [
        (a, b) for a in exits for b in inside if set(a).isdisjoint(b)
    ]
    valid = np.array([fields[:, a[0][0]] == 1 for a in actions]).T
    costs = np.stack([sum(prices[e] for e in a) for a in actions], axis=1)
    require(costs.dtype == object and np.all(valid.any(axis=1)), "Feasible exits")

    @lru_cache(None)
    def split(rows, v):
        groups = {}
        for i in rows:
            groups.setdefault(int(fields[i, v]), []).append(i)
        return [(val, tuple(r)) for val, r in sorted(groups.items())]

    @lru_cache(None)
    def leaf(rows, h):
        ok = np.flatnonzero(valid[list(rows)].all(axis=0))
        return min(
            ((sum(int(costs[i, a, h]) for i in rows), int(a)) for a in ok),
            default=None,
        )

    @lru_cache(None)
    def adaptive(rows, depth, h):
        ans = leaf(rows, h)
        if depth:
            for v in sites[:9]:
                parts = split(rows, v)
                if len(parts) == 1:
                    continue
                tests = [(key, adaptive(r, depth - 1, h)) for key, r in parts]
                if any(t is None for _, t in tests):
                    continue
                score = sum(t[0] for _, t in tests)
                if ans is None or score < ans[0]:
                    ans = score, (v, {k: t[1] for k, t in tests})
        return ans

    all_rows = tuple(range(n))

    def fixed(which, h):
        sets = [all_rows]
        for j in which:
            sets = [r for old in sets for _, r in split(old, j)]
        bins = [leaf(r, h) for r in sets]
        if None in bins:
            return None
        return sum(t[0] for t in bins), dict(zip(sets, (t[1] for t in bins)))

    def fixed_min(depth, h):
        return min(
            (res[0], which)
            for which in combinations(sorted(core), depth)
            if (res := fixed(which, h)) is not None
        )

    def avg(x):
        return F(x, unit * n)

    def show(x):
        return {"exact": str(avg(x)), "decimal": round(float(avg(x)), 10)}

    def trace(policy, rows, path=()):
        if isinstance(policy, int):
            return [(path, rows, policy)]
        v, branches = policy
        return [
            out
            for val, r in split(rows, v)
            for out in trace(branches[val], r, path + ((v, val),))
        ]

    def audit(cells, optimum):
        # Follow only the quoted records. Verify coverage, signs, and the
        # work of the first (optional) swap before adding the exit price.
        require(sorted(i for _, r, _ in cells for i in r) == list(all_rows), "Coverage")
        tree = []
        first = total = positive = links = 0
        for record, rows, a in cells:
            exit_edge, *extra = actions[a]
            v, w = exit_edge
            require(
                all(fields[i, v] == 1 and fields[i, w] == 0 for i in rows)
                and w not in sites
                and not (set(graph.neighbors(w)) & (core - {v}))
                and not nx.is_connected(graph.subgraph(core ^ {v, w})),
                "Every exit moves a colour to a vacancy and disconnects",
            )
            step = sum(int(prices[e][i, 1]) for e in extra for i in rows)
            require(step <= 0, "Unnecessary first payment")
            first += step
            gain = sum(int(costs[i, a, 1]) for i in rows)
            total += gain
            positive += sum(int(costs[i, a, 0] > 0) for i in rows)
            # Swapping two distinct charges gives one eligible neighbour
            # exactly when the other word survives the same measurement.
            # The booked permutations preserve these Hamming distances.
            block = q[list(rows)]
            degree = ((block[:, None] != block).sum(axis=2) == 2).sum(axis=1)
            require(max(degree) <= 7, "Known exit excludes its weak exchange")
            links += int(degree.sum())
            tree.append(
                {
                    "observed_owner_and_thirds": record,
                    "assignments": len(rows),
                    "ordered_exchanges": extra + [exit_edge],
                    "conditional_upper": str(F(gain, unit * len(rows))),
                }
            )
        require(total == optimum < 0 and positive > 0, "Mean versus individual")
        return dict(
            mean_first_upper=show(first),
            mean_total_upper=show(total),
            guaranteed_positive_assignments=positive,
            joint_score_upper=str(F(links, n)),
            decisions=tree,
        )

    lower2 = adaptive(all_rows, 2, 0)[0]
    lower3 = fixed_min(3, 0)[0]
    require(lower2 > 0 and lower3 > 0, "Reading minima")
    adaptive_price, tree = adaptive(all_rows, 3, 1)
    fixed_price, which = fixed_min(4, 1)
    groups = fixed(which, 1)[1]
    fixed_cells = [
        ([(j, int(fields[r[0], j])) for j in which], r, a) for r, a in groups.items()
    ]
    one = sum(
        min(int(costs[i, a, 0]) for a in range(len(exits)) if valid[i, a])
        for i in all_rows
    )
    require(one > 0, "Even complete information cannot make one colour exit cheap")
    return dict(
        sites=sites,
        exits=exits,
        internal=inside,
        action_count=len(actions),
        all_charges_exit_only_lower=show(one),
        adaptive_two_lower=show(lower2),
        fixed_three_lower=show(lower3),
        adaptive_three=audit(trace(tree, all_rows), adaptive_price),
        fixed_four=audit(fixed_cells, fixed_price),
    )


def run(archive, ldc):
    join.check()
    source = (HERE / "readings.json").read_bytes()
    records = json.loads(source)
    graph = enrollment(archive)
    native = native_columns(ldc)
    require(
        records["level1_manifest_sha256"] == MANIFESTS["level1"]
        and native["wasm_sha256"] == records["wasm_sha256"]
        and native["reader_sha256"] == records["reader_sha256"]
        and len(graph) == 80
        and len(graph.edges) == 105,
        "Release, graph and exchange columns",
    )
    m = Meter(graph)
    report = {
        "release": records["release"],
        "source_sha256": sha256(source).hexdigest(),
        "level1_manifest_sha256": MANIFESTS["level1"],
        "wasm_sha256": records["wasm_sha256"],
    }
    for i, name in enumerate(("neutral", "positive")):
        r = sector(graph, m, records["outcomes"][3 * i])
        print(name, r["action_count"])
        for key, item in r.items():
            if isinstance(item, dict):
                print(key, item.get("decimal", item.get("mean_total_upper")))
        report[name] = r
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.archive, args.ldc), indent=2) + "\n"
    dest = HERE / "feedback.json"
    if args.write:
        dest.write_text(result)
    else:
        require(dest.read_text() == result, "Changed decision table")
