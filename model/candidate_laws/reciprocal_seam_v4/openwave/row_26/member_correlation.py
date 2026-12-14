"""Fresh one-sweep terminal counts, grouped by original strict partners."""

import argparse
from collections import Counter
import json
from pathlib import Path

import networkx as nx
import numpy as np

from . import collective_index as ci, group_return as gr, neutral_control as nc
from ..rest_reference.eligible import require
from ...dynamics import Sector

OUT = Path(__file__).with_suffix(".json")
SAMPLES = (4078970365, 4078072624, 4077605815)


def extract(root):
    meta, pat = [json.loads(nc.pinned(root, k, v)) for k, v in nc.PINS.items()]
    require(
        pat["labels"] == nc.LABELS
        and meta["manifest_sha256"] == pat["manifest_sha256"] == ci.g.PIN,
        "labels or source",
    )
    data = gr.build(root)
    require(data == gr.DATA.read_bytes(), "bridge classification")
    groups = ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))[0]
    chosen = {
        (int(r["topology"]), int(r["pattern"])): int(r["id"])
        for r in groups[np.isin(groups["id"], SAMPLES)]
    }
    product = []
    examples = []
    for t in meta["topologies"]:
        if t["cycles"]:
            continue
        edges = t["strict"] + t["quiet"]
        graph = nx.Graph(edges)
        require(
            nx.is_tree(graph)
            and max(dict(graph.degree).values()) <= 3
            and len(graph.edges) == len(edges),
            "tree",
        )
        require(
            sorted((v, e) for e in t["quiet"] for v in e)
            == sorted((v, e) for v, e in t["ends"]),
            "bridge ends",
        )
        for k, (_, word, bits) in enumerate(pat["topologies"][str(t["id"])], 1):
            key = (t["id"], k)
            require(set(bits) <= {"0", "1"}, "priority")
            if (
                not any((word[a] in "AC") != (word[b] in "AC") for a, b in t["quiet"])
                and "1" not in bits
            ):
                product.append(key)
            if key in chosen:
                examples.append(
                    dict(
                        group=chosen[key],
                        key=key,
                        letters=word,
                        bits=bits,
                        strict=t["strict"],
                        quiet=t["quiet"],
                        ends=t["ends"],
                    )
                )
    return dict(product_patterns=sorted(product), examples=examples)


def order(x):
    edges = x["strict"] + x["quiet"]
    prec = nx.DiGraph()
    prec.add_nodes_from(range(len(edges)))
    for (i, e), b in zip(x["ends"], x["bits"], strict=True):
        j = next(k for k, f in enumerate(x["strict"]) if i in f)
        q = edges.index(e)
        prec.add_edge(j, q) if b == "1" else prec.add_edge(q, j)
    # Both quiet links have disjoint holders in these three panels.
    require(
        len(set(sum(x["quiet"], []))) == 2 * len(x["quiet"]), "missing quiet precedence"
    )
    return [edges[j] for j in nx.lexicographical_topological_sort(prec)]


def guide(x, f):
    edges = order(x)
    word = x["letters"]
    fields = []
    for a, b in edges:
        if [a, b] in x["strict"]:
            e = f + 3 * ("B" in (word[a], word[b]))
            fields.append(e if word[a] in "AB" else -e)
        else:
            fields.append(-f if word[a] in "BD" and word[b] in "AC" else f)
    return Sector(edges, {i: 5 if w in "AC" else 4 for i, w in enumerate(word)}, fields)


def read(x, f):
    s = guide(x, f)
    probs = abs(s.evolve(len(s.layers))) ** 2
    lower = (np.asarray(s.words) == 5).astype(int)
    result = []
    for a, b in x["quiet"]:
        tree = nx.Graph(s.edges)
        tree.remove_edge(a, b)
        side = sorted(nx.node_connected_component(tree, a))
        total = lower[:, side].sum(axis=1)
        p = float(probs @ (total != total[0]))
        result.append(round(p, 12))
    return dict(
        layers=[[list(s.edges[k]) for k in layer] for layer in s.layers],
        bridge_changes=result,
        return_all=round(float(probs[0]), 12),
    )


def results(inputs):
    receipt = json.loads(gr.OUT.read_bytes())
    groups = ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))[0]
    ind = gr.panels(ci.g.clock.checked(gr.DATA, receipt["patterns_sha256"]), groups)
    product = set(map(tuple, inputs["product_patterns"]))
    counts = Counter()
    for (t, k, n, opened), freq in Counter(
        zip(
            groups["topology"].tolist(),
            groups["pattern"].tolist(),
            groups["repairs"].tolist(),
            (groups["flags"] & 3 != 0).tolist(),
            strict=True,
        )
    ).items():
        lo, hi, rings = gr.decode(ind[t, k], n)
        if (t, k) in product:
            require(not (lo or hi or rings), "product control")
        label = (
            "rings"
            if rings
            else "open"
            if opened
            else "unlike"
            if lo
            else "product"
            if (t, k) in product
            else "equal_strict_first"
        )
        counts[label] += freq
    require(product <= ind.keys(), "patterns")
    require({x["group"] for x in inputs["examples"]} == set(SAMPLES), "examples")
    readings = {}
    for x in inputs["examples"]:
        row = groups[groups["id"] == x["group"]][0]
        require(
            not (int(row["flags"]) & 3)
            and list(x["key"]) == [row["topology"], row["pattern"]],
            "group link",
        )
        readings[str(x["group"])] = {str(f): read(x, f) for f in gr.FIELDS}
    return dict(
        manifest_sha256=ci.g.PIN,
        catalogue_sha256=nc.PINS,
        inputs=inputs,
        counts=counts,
        correlated=counts["unlike"] + counts["equal_strict_first"],
        readings=readings,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path)
    root = parser.parse_args().catalogue
    inputs = extract(root) if root else json.loads(OUT.read_bytes())["inputs"]
    print(json.dumps(results(inputs), indent=2))
