"""Infer a single rotor walk from directed payment counts without its starting hands."""

from collections import Counter, defaultdict


def _tree_to(end, choices, forced=None):
    """One permissible last-exit tree, or None if a paying site cannot reach the end."""
    predecessors = defaultdict(list)
    for payer, hands in choices.items():
        for first, last in hands:
            if forced is None or payer != forced[0] or first == forced[1]:
                predecessors[last].append(payer)

    tree = {}
    queue = [end]
    for v in queue:
        for u in predecessors[v]:
            if u not in tree:
                tree[u] = v
                queue.append(u)
    return tree if len(tree) == len(choices) else None


def _unique_tree(tree, choices, end):
    """An alternative last exit can replace its tree edge iff it leaves its subtree."""
    children = defaultdict(list)
    for u, v in tree.items():
        children[v].append(u)
    entered, left = {}, {}
    stack = [(end, False)]
    while stack:
        vertex, closing = stack.pop()
        if closing:
            left[vertex] = len(entered)
        else:
            entered[vertex] = len(entered)
            stack.append((vertex, True))
            stack.extend((child, False) for child in children[vertex])
    for u, hands in choices.items():
        for _, v in hands:
            if v != tree[u] and not entered[u] <= entered[v] < left[u]:
                return False
    return True


def possibilities(flow, roster, start, end):
    """Return feasible first destinations (sorted) and uniqueness of the entire station path.

    The endpoint has no issues. An inconsistent multiset returns ([], False);
    the empty walk from a station to itself returns ([], True). Each paying
    station's three distinct destinations are given cyclically in roster[u][0].
    """
    if not flow:
        return [], start == end

    outgoing = defaultdict(Counter)
    divergence = Counter()
    for (u, v), amount in flow.items():
        if amount <= 0 or u == end:
            return [], False
        outgoing[u][v] = amount
        divergence[u] += amount
        divergence[v] -= amount
    if start == end or start not in outgoing or end not in divergence:
        return [], False
    if any(value != (u == start) - (u == end) for u, value in divergence.items()):
        return [], False

    choices = {}
    for u, counts in outgoing.items():
        doors = roster[u][0]
        if len(doors) != 3 or len(set(doors)) != 3:
            raise ValueError(f"Expected three distinct cyclic doors at {u}")
        turns = sum(counts.values())
        rounds, remainder = divmod(turns, 3)
        choices[u] = []
        for first in range(3):
            if all(
                counts[v] == rounds + ((j - first) % 3 < remainder)
                for j, v in enumerate(doors)
            ):
                choices[u].append((doors[first], doors[(first + turns - 1) % 3]))
        if not choices[u]:
            return [], False

    # A full walk's last departures point toward its terminal. Conversely,
    # if those departures form a tree, following the local lists cannot stop
    # early. The unused edges would be balanced after an early arrival at end,
    # and each nonempty unused list would lead along its last exit to another
    # site with unused issues, ultimately to end, which has none.
    tree = _tree_to(end, choices)
    if tree is None:
        return [], False
    starts = sorted(
        first
        for first, _ in choices[start]
        if _tree_to(end, choices, (start, first)) is not None
    )
    # Different permitted phases have different last doors and different local
    # lists. If another tree exists, a deepest changed vertex in the original
    # tree cannot have chosen a descendant, whose unchanged path returns to it.
    return starts, _unique_tree(tree, choices, end)


def self_test():
    """Compare to all starting hands, and to unrestricted walks with impossible counts."""
    from itertools import product

    def key_of(path):
        return tuple(sorted(Counter(zip(path, path[1:])).items()))

    def compare(roster, start, end, arbitrary_depth):
        known = defaultdict(set)
        payers = [v for v in roster if v != end]
        for initial in product(range(3), repeat=len(payers)):
            hand = dict(zip(payers, initial, strict=True))
            path = [start]
            while path[-1] != end:
                u = path[-1]
                path.append(roster[u][0][hand[u]])
                hand[u] = (hand[u] + 1) % 3
                assert len(path) <= 1000, "Finite test graph must reach its terminal"
            known[key_of(path)].add(tuple(path))

        # Include directed counts consistent with some Euler walk but not with
        # any rotor hands on this graph. Checking only successful specimens
        # would miss false positives.
        candidates = set(known)
        stack = [(start,)]
        while stack:
            path = stack.pop()
            if path[-1] == end:
                candidates.add(key_of(path))
            elif len(path) - 1 < arbitrary_depth:
                stack.extend((*path, v) for v in roster[path[-1]][0])
        classes = Counter()
        for key in candidates:
            paths = known[key]
            expected = sorted({p[1] for p in paths}), len(paths) == 1
            assert possibilities(Counter(dict(key)), roster, start, end) == expected
            classes[(len(expected[0]), expected[1])] += 1
        return classes

    tetra = {u: ([v for v in range(4) if v != u],) for u in range(4)}
    cube = {u: ([u ^ 1, u ^ 2, u ^ 4],) for u in range(8)}
    classes = Counter()
    for graph, depths in ((tetra, 9), (cube, 10)):
        for start in range(1, len(graph)):
            classes.update(compare(graph, start, 0, depths))
    assert all(classes[k] > 0 for k in ((0, False), (1, True), (1, False), (2, False)))
    assert possibilities(Counter(), tetra, 0, 0) == ([], True)
    assert possibilities(Counter(), tetra, 1, 0) == ([], False)
    disconnected = Counter({(1, 0): 1, (2, 3): 1, (3, 2): 1})
    assert possibilities(disconnected, tetra, 1, 0) == ([], False)
    print(
        f"Checked {sum(classes.values())} distinct count specimens against exhaustive cyclic hands, plus empty and disconnected controls."
    )


if __name__ == "__main__":
    self_test()
