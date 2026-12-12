"""Minimum first-increment bank retaining every target-only linear contrast."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import subprocess

from . import solve as s


def dimension(bank, labels, targets):
    """Dimension of the row span intersected with the target coordinates."""
    total, outside = s.Span(), s.Span()
    for k in labels:
        total.insert(k, bank[k])
        outside.insert(k, {j: x for j, x in bank[k].items() if j not in targets})
    return len(total.rows) - len(outside.rows)


def choose(bank, targets):
    # Only directions matter. Keep the first address of each projective row.
    first, incident = {}, defaultdict(set)
    for label, row in sorted(bank.items()):
        scale = row[min(row)]
        key = tuple(sorted((j, w / scale) for j, w in row.items()))
        if key not in first:
            first[key] = label
            for j in row:
                incident[j].add(label)
    selected, counts, seen = [], Counter(), set()
    for x in sorted(targets):
        if x in seen:
            continue
        todo, block = {x}, set()
        while todo:
            i = todo.pop()
            seen.add(i)
            for k in incident[i] - block:
                block.add(k)
                todo.update(bank[k].keys() - seen)
        labels = sorted(block)
        d = dimension(bank, labels, targets)
        if not d:
            continue
        picked = next(
            subset
            for n in range(d, len(labels) + 1)
            for subset in combinations(labels, n)
            if dimension(bank, subset, targets) == d
        )
        counts[d, len(picked)] += 1
        selected.extend(picked)
    return sorted(selected), counts


def run():
    panels = s.chart()
    targets, columns, bank = set(), set(), {}
    for j, p in enumerate(panels):
        local, _, (rows, _) = s.operators(p)
        targets.update(local)
        columns.update(s.contact(t)[0] for t in p["taps"] if t[8])
        for i, row in rows.items():
            tap = p["taps"][i]
            if row and not (tap[6] and tap[7]):
                s.check(not tap[8], "strict source used as listener")
                bank[j, i] = row
    selected, counts = choose(bank, targets)
    s.check(
        counts == {(1, 1): 350, (1, 2): 19, (2, 2): 32, (2, 3): 15, (3, 3): 1},
        "minimum",
    )
    s.check(
        len(bank) == 54236
        and len(selected) == 500
        and sum(d * n for (d, _), n in counts.items()) == 466,
        "first bank",
    )
    # Selection uses geometry and guard flags alone. Read only the chosen entries.
    raw = json.loads(
        subprocess.check_output(["node", s.RECEIVE, s.FIELD, s.PATCH, "later"])
    )
    chosen = {(j, 1, i): (bank[j, i], F(raw[j]["peer"][str(i)])) for j, i in selected}
    targets = sorted(targets)
    span, values, [(rank, results, queries)] = s.reconstruct(targets, [chosen])
    s.check(
        rank == 500
        and len(queries) == 15
        and len(targets) == 481
        and sum(not tail for tail, _ in results.values()) == 450,
        "target recovery",
    )
    truth = s.unseal(sorted(columns))
    s.verify_recipes(results, chosen, truth)
    for i in queries:
        s.check(span.insert(i, {i: 1}), "redundant supplement")
        values[i] = truth[i]
    for i in targets:
        tail, recipe = span.reduce({i: 1})
        s.check(not tail and s.dot(recipe, values) == truth[i], "reconstruction")
    return {"first": selected, "direct": queries}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--list", action="store_true", help="emit the two coordinate lists"
    )
    args = parser.parse_args()
    blob = json.dumps(run(), separators=(",", ":")) + "\n"
    if args.list:
        print(blob, end="")
    else:
        print("500 first increments + 15 direct reports, 481 targets verified")
        print("SHA-256 of --list", sha256(blob.encode()).hexdigest())
