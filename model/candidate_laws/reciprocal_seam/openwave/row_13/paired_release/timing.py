"""Can any final two-group placement beat the released Q, whatever the field history?"""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import networkx as nx

from ..recovered_constituents.measure import HERE as PARENT
from ..released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, charges, prepare


def shapes(graph, available):
    choices = {i: [] for i in range(3, 7)}
    patches = {frozenset([i]) for i in available}
    for k in range(2, 7):
        patches = {
            p | {j}
            for p in patches
            for i in p
            for j in graph[i]
            if j in available and j not in p
        }
        if k >= 3:
            choices[k] = sorted(patches, key=lambda x: tuple(sorted(x)))
    return choices


def source(group, negative):
    for tips in combinations(sorted(group), 3):
        for lower in sorted(group - set(tips)) if negative else [None]:
            yield tips, lower


def search(graph, m, pack, row, letters, move=None):
    centres, missing, exterior = row[:3]
    stock, pairs = prepare(graph, pack, centres, missing)
    tips = [i for pair in pairs for i in pair]
    for i in exterior:
        stock[i] = 1
    for t in missing:
        for i in graph[t]:
            if not stock[i]:
                stock[i] = 4
    for c, t in zip(centres, missing, strict=True):
        stock[c], stock[t] = 0, 6
    allowed = set(centres + tips) | {i for i, s in enumerate(stock) if not s}
    if move is not None:
        moved, vacancy = move
        require(
            vacancy in allowed and not stock[vacancy] and vacancy not in centres,
            "Outside vacancy",
        )
        allowed = (allowed | {moved}) - {vacancy}
    available = nx.node_connected_component(graph.subgraph(allowed), centres[0])
    options = shapes(graph, available)
    q = charges(stock)
    M = m.exact
    p = M @ q
    initial = int(q @ p)
    for i in centres + tips:
        q[i] = 0
    for c, t, letter in zip(centres, missing, letters, strict=True):
        if letter == "D":
            initial += 9 * m.den - 6 * (p[c] - p[t])
            q[t] = 0
    if move is not None:
        q[moved], q[vacancy] = q[vacancy], q[moved]
    p0 = M @ q
    base = int(q @ p0)
    cache = {}

    def local(group, negative):
        key = (group, negative)
        if key not in cache:
            records = []
            for triple, lower in source(group, negative):
                labels = tuple((a, 1) for a in triple) + (
                    () if lower is None else ((lower, -3),)
                )
                r = sum((n * M[i] for i, n in labels), start=0)
                value = sum(n * (2 * p0[i] + r[i]) for i, n in labels)
                records.append((value, labels, r))
            cache[key] = sorted(records, key=lambda r: r[0])
        return cache[key]

    least = None
    place = None
    trials = 0
    valid = (
        [(4, True, True)]
        if letters.count("D") == 2
        else [(3, False, True), (4, True, False), (4, False, True)]
    )
    for k, x, y in valid:
        for a in options[k]:
            excluded = a | set.union(*(set(graph[i]) for i in a))
            for b in options[9 - k]:
                if excluded & b:
                    continue
                B = local(b, y)
                for first, L, r in local(a, x):
                    for second, R, _ in B:
                        trials += 1
                        diff = (
                            base
                            + first
                            + second
                            + 2 * sum(n * r[i] for i, n in R)
                            - initial
                        )
                        if least is None or diff < least:
                            least = diff
                            place = [sorted(a), sorted(b), L, R]
                        if diff <= 0:
                            break
                    if least is not None and least <= 0:
                        break
                if least is not None and least <= 0:
                    break
            if least is not None and least <= 0:
                break
        if least is not None and least <= 0:
            break
    if least is None and move is not None:
        return None
    require(least is not None and place is not None, "Missing geometry")
    q2 = q.copy()
    for i, n in (*place[2], *place[3]):
        q2[i] = n
    require(sum(q2) == 0 and int(q2 @ (M @ q2)) == least + initial, "Full work")
    return {
        "tested": trials,
        "change": str(least),
        "exhausted_above": least > 0,
        "placement": place,
    }


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    packs = json.loads((PARENT / "readings.json").read_bytes())["packings"]
    forms = json.loads((HERE / "connected.json").read_bytes())
    barriers = json.loads((HERE / "barriers.json").read_bytes())
    receipts = {}
    counts = Counter()
    for order, case in barriers["orders"].items():
        for ix, entries in enumerate(case["rows"]):
            for arm, record in zip(barriers["arms"], entries, strict=True):
                if "two_triplets" not in record:
                    continue
                row = forms["orders"][order]["rows"][ix]
                one = search(graph, m, packs[order], row, arm)
                receipts[f"{order}/{ix}/{arm}"] = one
                kind = "charged" if arm.count("U") == 2 else "neutral"
                counts[
                    kind + ("_positive" if one["exhausted_above"] else "_trial")
                ] += 1
    return {
        "release": forms["release"],
        "level1_manifest_sha256": forms["level1_manifest_sha256"],
        "protocol_sha256": sha256((HERE / "TIMING.md").read_bytes()).hexdigest(),
        "work_change_denominator": str(18 * m.den),
        "counts": dict(counts),
        "records": receipts,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "timing.json"
    if args.write:
        dest.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Timing controls changed")
    print(result["counts"])
