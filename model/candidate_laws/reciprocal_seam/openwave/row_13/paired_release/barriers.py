"""Resolve topological exclusions and positive peak work on the staged exchange instrument."""

import argparse
import json
from collections import Counter
from heapq import heappop, heappush
from itertools import count
from pathlib import Path

import networkx as nx

from ....electric import CHARGE_THIRDS
from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, charges, prepare
from .routes import check, parts


def geometry(graph, initial, first):
    """Establish achievability ignoring work, using transpositions on the available component."""
    component = nx.node_connected_component(
        graph.subgraph([i for i, v in enumerate(initial) if v != 7]), first
    )
    # A disconnect needs two nonadjacent occupied groups. At least one
    # free slot can be insufficient on e.g. a cycle, so enumerate a small
    # connected group against all remaining addresses.
    subsets = {frozenset([i]) for i in component}
    disconnect = False
    both = False
    for k in (1, 2, 3, 4):
        for subset in subsets:
            near = set.union(*(set(graph[i]) for i in subset)) | set(subset)
            outside = component - near
            if len(outside) < 9 - k:
                continue
            disconnect = True
            if (k == 4 or (k == 3 and initial.count(5) == 1)) and (
                max(map(len, nx.connected_components(graph.subgraph(outside)))) >= 9 - k
            ):
                both = True
                break
        if both:
            break
        subsets = {
            s | {j}
            for s in subsets
            for i in s
            for j in graph[i]
            if j in component and j not in s
        }
    return len(component), disconnect, both


def minimax(graph, adjacency, den, potential, initial, both):
    """Dijkstra's algorithm with maximum replacing addition. Read at extraction."""
    serial = count()
    costs = {(initial, ()): 0}
    heap = [(0, next(serial), initial, (), 0, ())]
    result = {}
    done = set()
    while heap:
        peak, _, stock, changes, change, path = heappop(heap)
        key = stock, changes
        if key in done:
            continue
        done.add(key)
        groups = parts(adjacency, stock)
        counts = [sum(stock[i] == 1 for i in group) for group in groups]
        if sum(n > 0 for n in counts) >= 2:
            result.setdefault("disconnect", (peak, path))
            if not both:
                return result
        if counts == [3, 3] and all(
            sum(stock[i] == 5 for i in group) <= 1 for group in groups
        ):
            result["two_triplets"] = (peak, path)
            return result
        shift = dict(changes)
        candidates = sorted(
            {
                (min(i, j), max(i, j))
                for i, v in enumerate(stock)
                if v in (1, 4, 5)
                for j in graph[i]
                if stock[j] != 7 and stock[j] != v
            }
        )
        for a, b in candidates:
            delta = CHARGE_THIRDS[stock[b]] - CHARGE_THIRDS[stock[a]]
            flux = potential[a] - potential[b] + shift.get((a, b), 0) * den
            after = change + delta * (2 * flux + den * delta)
            amt = max(peak, after)
            moved = bytearray(stock)
            moved[a], moved[b] = moved[b], moved[a]
            moved = bytes(moved)
            current = shift.copy()
            if delta:
                current[a, b] = current.get((a, b), 0) + delta
                if not current[a, b]:
                    del current[a, b]
            shifts = tuple(sorted(current.items()))
            key = moved, shifts
            if costs.get(key, amt + 1) > amt:
                costs[key] = amt
                heappush(
                    heap, (amt, next(serial), moved, shifts, after, path + ((a, b),))
                )
    raise ValueError("A feasible destination was never reached")


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    adjacency = [set(graph[i]) for i in graph]
    inputs = json.loads((PARENT / "readings.json").read_bytes())
    connected = json.loads((HERE / "connected.json").read_bytes())
    routes = json.loads((HERE / "routes.json").read_bytes())
    colour = json.loads((HERE / "readings.json").read_bytes())["witness"][
        "independent_three_colour_singlets"
    ]
    output = {}
    for order, case in connected["orders"].items():
        pack = inputs["packings"][order]
        summary = {s: Counter() for s in ("charged", "neutral")}
        answers = []
        for ix, (centres, missing, exterior, _, _) in enumerate(case["rows"]):
            stocks, pairs = prepare(graph, pack, centres, missing)
            tips = [i for pair in pairs for i in pair]
            for i in exterior:
                stocks[i] = 1
            for t in missing:
                for a in graph[t]:
                    if not stocks[a]:
                        stocks[a] = 4
            for c, t in zip(centres, missing, strict=True):
                stocks[c], stocks[t] = 0, 6
            p = [int(v) for v in m.exact @ charges(stocks)]
            subset = [7 if v else 0 for v in stocks]
            for i in tips:
                subset[i] = 1
            row = []
            for j, arm in enumerate(routes["arms"]):
                kind = "neutral" if arm.count("D") == 2 else "charged"
                observed = routes["orders"][order]["rows"][ix][j]
                for c, s in zip(centres, arm, strict=True):
                    subset[c] = 4 if s == "U" else 5
                initial = bytes(subset)
                n, disconnect, both = geometry(graph, initial, tips[0])
                receipt = {"available": n}
                need = (
                    both
                    and "two_triplets" not in observed
                    or disconnect
                    and "disconnect" not in observed
                )
                updated = (
                    minimax(graph, adjacency, m.den, p, initial, both) if need else {}
                )
                for label, possible in [
                    ("disconnect", disconnect),
                    ("two_triplets", both),
                ]:
                    if label in observed:
                        require(
                            possible
                            and (label not in updated or updated[label][0] == 0),
                            "Geometry mismatch",
                        )
                        summary[kind][label + "_free"] += 1
                    elif not possible:
                        summary[kind][label + "_no_geometry"] += 1
                    else:
                        peak, path = updated[label]
                        require(peak > 0, "A cheaper route was missed")
                        record = check(
                            graph, adjacency, m.den, p, initial, path, tips, budget=peak
                        )
                        require(
                            max(map(int, record[1])) == peak, "Path fails to meet peak"
                        )
                        if label == "two_triplets":
                            # Equal-charge exchanges do not enter the cost graph.
                            # They can select a nonorthogonal product of singlets.
                            if colour[str(tuple(record[2][0]))] == "0":
                                for a, b in sorted(graph.edges):
                                    if a in tips and b in tips:
                                        trial = check(
                                            graph,
                                            adjacency,
                                            m.den,
                                            p,
                                            initial,
                                            ((a, b),) + path,
                                            tips,
                                            budget=peak,
                                        )
                                        if colour[str(tuple(trial[2][0]))] != "0":
                                            record = trial
                                            break
                            record.append(colour[str(tuple(record[2][0]))])
                            require(record[-1] == "1/3", "Terminal singlet projection")
                        summary[kind][label + "_positive"] += 1
                        receipt[label] = record
                row.append(receipt)
            answers.append(row)
        output[order] = {"summary": summary, "rows": answers}
    return {
        k: routes[k]
        for k in (
            "release",
            "level1_manifest_sha256",
            "work_change_denominator",
            "extended_protocol_sha256",
            "arms",
        )
    } | {"orders": output}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "barriers.json"
    if args.write:
        dest.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Changed minimax barriers")
    for order, d in result["orders"].items():
        print(order, d["summary"])
