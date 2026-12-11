"""Close the measured bridge comparison with an absolute field on the entire enrolled sphere."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms
from ...row_12.closed_components.measure import MANIFESTS, fetch_inputs
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from .leaf_phase import census

HERE = Path(__file__).resolve().parent


def spanning_tree(graph, root, reverse):
    parents = {root: None}
    pending = deque([root])
    while pending:
        a = pending.popleft()
        for b in sorted(graph[a], reverse=reverse):
            if b not in parents:
                parents[b] = a
                pending.append(b)
    return parents


def dress(labels, tree):
    balance = Counter({i: CHARGE_THIRDS[s] for i, s in labels.items()})
    field = {}
    for a, b in reversed(tree.items()):
        if b is None:
            if balance[a]:
                raise ValueError("Absolute Gauss is impossible on this component")
        else:
            field[min(a, b), max(a, b)] = balance[a] if a < b else -balance[a]
            balance[b] += balance[a]
    return field


def check_gauss(n, labels, field):
    div = Counter()
    for (a, b), e in field.items():
        div[a] += e
        div[b] -= e
    if any(div[a] != CHARGE_THIRDS[labels.get(a, 4)] for a in range(n)):
        raise ValueError("Global absolute field and the sharp stocks disagree")


def measure(graph, tree, sources, reverse):
    selected = {tuple(sorted((a, b))) for a, b in sources}
    system = {a for pair in sources for a in pair}
    outside = sorted(
        set(tree) - system - {v for a in system for v in graph[a]}, reverse=reverse
    )
    donors = outside[: 3 * len(sources)]
    labels = dict.fromkeys(donors, 1)
    for leaf, hub in sources:
        labels[leaf], labels[hub] = 0, 6
    # In this full-sphere preparation only a named leaf is vacant. A
    # successful write converts both participants into singles and cannot
    # create another vacancy or double at a later service.
    active = {
        tuple(sorted((a, b)))
        for a in labels
        if labels[a] == 0
        for b in graph[a]
        if labels.get(b, 4) == 6
    }
    if active != selected:
        raise ValueError("Unexpected primary write on the complete enrollment")
    initial = dress(labels, tree)
    check_gauss(len(graph), labels, initial)
    base = sum(e * e for e in initial.values())
    choices = []
    for leaf, hub in sources:
        edge = tuple(sorted((leaf, hub)))
        sign = 1 if edge[0] == leaf else -1
        incoming = sign * initial[edge]
        if incoming:
            raise ValueError("A vacant leaf has nonzero outgoing flux")
        choices.append(repair_terms(0, 6, flux=incoming))
    readings = Counter()
    for terms in product(*choices):
        field = initial.copy()
        stocks = labels.copy()
        count = 0
        weight = Q(1)
        for (leaf, hub), term in zip(sources, terms, strict=True):
            edge = tuple(sorted((leaf, hub)))
            field[edge] = term.flux if edge[0] == leaf else -term.flux
            stocks[leaf], stocks[hub] = term.left, term.right
            weight *= Q(term.amplitude) ** 2
            count += int(term.left == 5)
        check_gauss(len(graph), stocks, field)
        twice_gap = sum(e * e for e in field.values()) - base
        if twice_gap != 9 * count:
            raise ValueError("Whole-field energy fails the separated-bridge prediction")
        readings[count, twice_gap] += weight
    if sum(readings.values()) != 1:
        raise ValueError("Missing signed output branch")
    return dict(
        donors=donors,
        initial_squared_flux=base,
        branches=4 ** len(sources),
        whole_field=[
            dict(charged_leaves=n, twice_gap=e, probability=str(w))
            for (n, e), w in sorted(readings.items())
        ],
    )


def run(archive):
    levels, graph = census(archive)
    _, data = fetch_inputs(archive, "level4")
    absolute = np.frombuffer(data["electric.i8"], dtype="i1").reshape(-1, 8)
    leaves = [
        (s["leaf"], s["peer"])
        for s in levels[-1]["strict_leaves"]
        if s["charge"] == -3 and s["initial"] == 0
    ]
    component = spanning_tree(graph, leaves[0][0], False)
    panels = []
    for n in (1, 2):
        for group in combinations(leaves, n):
            arms = []
            for reverse in (False, True):
                root = max(component) if reverse else min(component)
                tree = spanning_tree(graph, root, reverse)
                if tree.keys() != component.keys() or any(
                    a not in tree for pair in group for a in pair
                ):
                    raise ValueError("The two trees or the source component differ")
                arms.append(measure(graph, tree, group, reverse))
            if (
                arms[0]["donors"] == arms[1]["donors"]
                or arms[0]["whole_field"] != arms[1]["whole_field"]
            ):
                raise ValueError("The independent field reference changed the gap")
            panels.append(dict(sources=group, dressings=arms))
    group = list(component)
    charges = [int(absolute[group, k].astype(int).sum()) for k in (5, 6)]
    if charges[0] != charges[1] or not charges[0]:
        raise ValueError("The original component charge baseline changed")
    return dict(
        manifest=MANIFESTS["level4"],
        owners=len(graph),
        source_component_owners=len(component),
        archive_component_charge_thirds_before_after=charges,
        balanced_panels=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "absolute-bridge.json").read_text():
            raise SystemExit("Whole-sphere Gauss or field energy changed")
        print(
            "Verified every owner on both global field preparations and all strict branches."
        )
    else:
        print(result, end="")
