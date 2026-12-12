"""Reach a disconnected charged support without exceeding the initial field reading."""

import argparse
import json
from collections import Counter, deque
from hashlib import sha256
from pathlib import Path

from ....electric import CHARGE_THIRDS, swap_term
from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, charges, prepare


def parts(adjacency, stock):
    groups = []
    seen = {a for a, v in enumerate(stock) if v in (1, 4, 5)}
    while seen:
        group = {seen.pop()}
        rest = set(group)
        while rest:
            i = rest.pop()
            added = adjacency[i] & seen
            rest |= added
            group |= added
            seen -= added
        groups.append(group)
    return groups


def search(
    graph, adjacency, den, potential, initial, *, budget=0, first_disconnect=False
):
    """All intermediate 18 Q/18 changes have denominator den in the chosen integer scale."""
    trials = {}
    queue = deque([(initial, (), 0, ())])
    seen = {(initial, ())}
    while queue:
        stock, changes, change, path = queue.popleft()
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
            if after > budget:
                continue
            current = dict(shift)
            if delta:
                current[a, b] = current.get((a, b), 0) + delta
                if not current[a, b]:
                    del current[a, b]
            moved = bytearray(stock)
            moved[a], moved[b] = moved[b], moved[a]
            moved = bytes(moved)
            currents = tuple(sorted(current.items()))
            key = (moved, currents)
            if key in seen:
                continue
            seen.add(key)
            route = path + ((a, b),)
            groups = parts(adjacency, moved)
            counts = [sum(moved[i] == 1 for i in group) for group in groups]
            if sum(n > 0 for n in counts) >= 2 and "disconnect" not in trials:
                trials["disconnect"] = route
                if first_disconnect:
                    return trials, None
            if counts == [3, 3] and all(
                sum(moved[i] == 5 for i in group) <= 1 for group in groups
            ):
                trials["two_triplets"] = route
                return trials, None
            queue.append((moved, currents, after, route))
    return trials, len(seen)


def check(graph, adjacency, den, potential, initial, route, tips, budget=0):
    stock = list(initial)
    numbers = list(range(len(graph)))
    field = {(a, b): potential[a] - potential[b] for a, b in graph.edges}
    start = sum(v * v for v in field.values())
    costs = []
    for a, b in route:
        require(stock[a] != 7 and stock[b] != 7 and (a, b) in field, "Booked edge")
        term = swap_term(stock[a], stock[b], 0)
        field[a, b] += term.flux * den
        stock[a], stock[b] = term.left, term.right
        numbers[a], numbers[b] = numbers[b], numbers[a]
        v = sum(x * x for x in field.values()) - start
        require(v <= budget * den and v % den == 0, "Peak exceeds initial reading")
        costs.append(str(v // den))
    groups = parts(adjacency, stock)
    labels = sorted(
        sorted(tips.index(numbers[i]) for i in group if stock[i] == 1)
        for group in groups
    )
    return [route, costs, labels]


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    adjacency = [set(graph[i]) for i in graph]
    inputs = json.loads((PARENT / "readings.json").read_bytes())
    connected = json.loads((HERE / "connected.json").read_bytes())
    colour = json.loads((HERE / "readings.json").read_bytes())["witness"][
        "independent_three_colour_singlets"
    ]
    output = {}
    for order, case in connected["orders"].items():
        pack = inputs["packings"][order]
        summary = Counter()
        answers = []
        for centres, missing, exterior, _, arms in case["rows"]:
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
            for arm, observed in zip(connected["arms"], arms, strict=True):
                if arm in ("UUU", "DDD"):
                    continue
                for c, s in zip(centres, arm, strict=True):
                    subset[c] = 4 if s == "U" else 5
                initial = bytes(subset)
                paths, closed = search(graph, adjacency, m.den, p, initial)
                receipts = {
                    kind: check(graph, adjacency, m.den, p, initial, path, tips)
                    for kind, path in paths.items()
                }
                if closed is not None:
                    receipts["closed_sublevel_classes"] = closed
                if "disconnect" in paths:
                    if len(paths["disconnect"]) <= 4:
                        summary["disconnect_by_four"] += 1
                    summary["disconnect"] += 1
                    if len(paths["disconnect"]) <= 4 and (
                        observed[1] is None or not observed[1][0].startswith("-")
                    ):
                        summary[
                            "disconnect_by_four_without_cheaper_initial_detachment"
                        ] += 1
                if "two_triplets" in paths:
                    if len(paths["two_triplets"]) <= 4:
                        summary["two_triplets_by_four"] += 1
                    summary["two_triplets"] += 1
                    left = receipts["two_triplets"][2][0]
                    overlap = colour[str(tuple(left))]
                    receipts["two_triplets"].append(overlap)
                    if overlap == "1/3":
                        summary["two_triplets_first_route_nonzero_overlap"] += 1
                row.append(receipts)
            answers.append(row)
        output[order] = {"summary": dict(summary), "rows": answers}
    return {
        "release": inputs["release"],
        "level1_manifest_sha256": inputs["level1_manifest_sha256"],
        "extended_protocol_sha256": sha256(
            (HERE / "EXTENDED_ROUTES.md").read_bytes()
        ).hexdigest(),
        "protocol_sha256": sha256((HERE / "ROUTES.md").read_bytes()).hexdigest(),
        "work_change_denominator": str(18 * m.den),
        "arms": [a for a in connected["arms"] if a not in ("UUU", "DDD")],
        "orders": output,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "routes.json"
    if args.write:
        dest.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Changed routes")
    for order, d in result["orders"].items():
        print(order, d["summary"])
