"""Find separated apertures at fixed absolute currents and audit their booking paths."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from pathlib import Path

import networkx as nx

from ....electric import swap_term
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, charges, gradient


def targets(graph, stocks, centres, thirds, excluded):
    # Each local triple has two positive tips with a unique shared neighbour.
    by_label = {}
    for c in sorted(graph):
        if stocks[c] not in {0, 4, 5} or len(graph[c]) != 3:
            continue
        for a, b in combinations(sorted(graph[c]), 2):
            if not (1 <= stocks[a] <= 3 and 1 <= stocks[b] <= 3):
                continue
            if excluded & {a, b} or set(graph[a]) & set(graph[b]) != {c}:
                continue
            t = next(iter(set(graph[c]) - {a, b}))
            shell = {a, b, c}
            occupied = shell | set.union(*(set(graph[i]) for i in shell))
            by_label.setdefault(stocks[c], []).append((c, a, b, t, shell, occupied))
    found = {}
    for candidate in product(*(by_label[stocks[c]] for c in centres)):
        if any(x[4] & y[5] for x, y in combinations(candidate, 2)):
            continue
        matches = all(
            stocks[x[3]] == stocks[t] for x, t in zip(candidate, thirds, strict=True)
        )
        tag = "same_thirds" if matches else "cuts_only"
        found.setdefault(tag, [0, [x[:4] for x in candidate]])
        found[tag][0] += 1
    return found


def exchange_paths(graph, stocks, field, tips, target):
    active = tips.copy()
    word = []
    for j, wanted in enumerate(target):
        at = active[j]
        if at == wanted:
            continue
        if wanted in active:
            active[active.index(wanted)] = at
        active[j] = wanted
        word.append(min(nx.all_shortest_paths(graph, at, wanted)))
    require(active == target, "Delivery")
    before = stocks.copy()
    changes = field.copy()
    stock = stocks.copy()
    peak = F(0)
    for path in word:
        forward = list(pairwise(path))
        for a, b in forward + forward[:-1][::-1]:
            term = swap_term(stock[a], stock[b], changes[a, b])
            stock[a], stock[b] = term.left, term.right
            changes[a, b], changes[b, a] = term.flux, -term.flux
            delta = sum(changes[e] ** 2 - field[e] ** 2 for e in graph.edges) / 18
            peak = max(peak, delta)
        require(changes == field, "All terminal fluxes return")
    require(
        charges(stock) == charges(before)
        and all(
            stock[i] == before[i] for i in graph if i not in set(tips) | set(target)
        ),
        "External loads",
    )
    return {"paths": word, "max_excess_while_staged": str(peak)}


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    inputs = json.loads((HERE / "readings.json").read_bytes())
    results = {}
    for name, case in inputs["cases"].items():
        info = case["writes"]
        centres, thirds = info["centres"], info["thirds"]
        tips = [i for pair in info["pairs"] for i in pair]
        outcomes = {}
        for label in (["original"] if "original" in case else []) + list(info["arms"]):
            given = label == "original"
            recipe = case["original"] if given else info
            stock = recipe["initial_stocks"].copy()
            field = gradient(graph, m, charges(stock))
            if not given:
                for c, t, x in zip(centres, thirds, label, strict=True):
                    stock[c], stock[t] = (4, 5) if x == "U" else (5, 4)
                    field[c, t] -= int(x == "D") * 3
                    field[t, c] = -field[c, t]
            found = targets(
                graph, stock, centres, thirds, set(recipe.get("external", []))
            )
            trials = {}
            for category, (count, target) in found.items():
                out_tips = [i for _, a, b, _ in target for i in (a, b)]
                trials[category] = {
                    "count": count,
                    "target": target,
                    "changed_background_tips": sorted(set(out_tips) - set(tips)),
                    **exchange_paths(graph, stock, field, tips, out_tips),
                }
            outcomes[label] = trials
        results[name] = outcomes
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    receipt = HERE / "equal-current.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(receipt.read_bytes()), "Trials changed")
    for n, arms in result.items():
        print(n, {k: [x["count"] for x in v.values()] for k, v in arms.items()})
