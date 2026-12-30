"""Finite interval criterion, exact realizations and exhaustive small-order controls."""

from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb


def required_order(labels, relations):
    """Totalize each connected component of the interior comparability graph."""
    assert len(set(labels)) == len(labels)
    assert all(
        a in labels and b in labels and labels.index(a) < labels.index(b)
        for a, b in relations
    )
    assert all(
        (a, c) in relations for a, b in relations for u, c in relations if b == u
    )
    unassigned = set(labels)
    components = []
    for seed in labels:
        if seed not in unassigned:
            continue
        seen, queue = {seed}, [seed]
        while queue:
            a = queue.pop()
            for b in labels:
                if b not in seen and ((a, b) in relations or (b, a) in relations):
                    seen.add(b)
                    queue.append(b)
        components.append(tuple(x for x in labels if x in seen))
        unassigned -= seen
    extended = {pair for chain in components for pair in combinations(chain, 2)}
    minimum = sum(comb(len(chain), 2) for chain in components) - len(relations)
    assert relations <= extended and len(extended - relations) == minimum
    return components, extended, minimum


def completed(components):
    labels = [i for chain in components for i in chain]
    inner = {pair for chain in components for pair in combinations(chain, 2)}
    return (
        inner | {("P", "Q")} | {("P", i) for i in labels} | {(i, "Q") for i in labels}
    )


def unit_pair(k):
    """cos(t), sin(t) from t=2 arctan(k), with exact arithmetic."""
    return F(1 - k * k, 1 + k * k), F(2 * k, 1 + k * k)


def check_realizations(components):
    count = sum(map(len, components))
    span = count + 2
    sphere = {"P": (0, 1, 0, (1, 0, 0)), "Q": (span, -1, 0, (-1, 0, 0))}
    flat = {"P": (-span * span, 0), "Q": (span * span, 0)}
    for number, chain in enumerate(components, 1):
        dx, dy = unit_pair(number)
        for index, event in enumerate(chain, 1):
            ct, st = unit_pair(index)
            # These unit vectors lie in a great S² inside the spatial S³.
            sphere[event] = index, ct, st, (ct, st * dx, st * dy)
            flat[event] = index, number * span
    curved_order, flat_order = set(), set()
    for a, b in permutations(sphere, 2):
        ra, ca, sa, pos_a = sphere[a]
        rb, cb, sb, pos_b = sphere[b]
        dot = sum(u * v for u, v in zip(pos_a, pos_b, strict=True))
        if ra <= rb and dot >= ca * cb + sa * sb:
            curved_order.add((a, b))
        ta, xa = flat[a]
        tb, xb = flat[b]
        if tb - ta >= abs(xb - xa):
            flat_order.add((a, b))
    assert curved_order == flat_order == completed(components)


def all_chain_orders(labels):
    answers = set()
    for sequence in permutations(labels):
        for split in range(1 << max(0, len(labels) - 1)):
            chains = []
            for i, label in enumerate(sequence):
                if i == 0 or split & (1 << (i - 1)):
                    chains.append([])
                chains[-1].append(label)
            answers.add(
                frozenset(pair for chain in chains for pair in combinations(chain, 2))
            )
    return answers


def check_small_orders():
    checked = 0
    for size in range(6):
        labels = tuple(range(size))
        possible = tuple(combinations(labels, 2))
        candidates = all_chain_orders(labels)
        for mask in range(1 << len(possible)):
            order = {pair for i, pair in enumerate(possible) if mask & (1 << i)}
            if any((a, c) not in order for a, b in order for u, c in order if b == u):
                continue
            chains, _, cost = required_order(labels, order)
            assert cost == min(
                len(other) - len(order) for other in candidates if order <= other
            )
            check_realizations(chains)
            checked += 1
    assert checked == 408
    print(
        f"{checked} naturally labelled interior orders on up to five events: exact minimum verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    # Omit P and Q, which compare to every event; these labels are in topological order.
    labels = tuple("UVXYJ")
    inside = {("U", "X"), ("V", "Y")} | {(a, "J") for a in "UVXY"}
    chains, _, cost = required_order(labels, inside)
    assert (
        cost == 4
        and len(completed(chains)) == 21
        and len(inside) + 2 * len(labels) + 1 == 17
    )
    check_realizations(chains)
    reduced = {(a, b) for a, b in inside if b != "J"}
    branches, _, cost = required_order(labels[:-1], reduced)
    assert cost == 0 and len(completed(branches)) == 11
    check_realizations(branches)
    check_small_orders()
    print("Native seven-event order costs four comparisons; omitting J costs zero.")
