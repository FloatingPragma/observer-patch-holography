"""Restrictions on extending a fixed two-home generator to the native charts."""

from itertools import combinations

from ..janus import network


def edges(level):
    near = network.levels()[level][0].across.tolist()
    return {tuple(sorted((h, j))) for h, row in enumerate(near) for j in row}


def forced_pairs(contacts):
    """Keep the first endpoint a leaf among the vertices still to be matched."""
    near = {}
    for u, v in contacts:
        near.setdefault(u, set()).add(v)
        near.setdefault(v, set()).add(u)
    pairs = []
    remaining = set(near)
    while remaining:
        links = {u: near[u] & remaining for u in remaining}
        candidates = ((len(row), -len(links[v]), u, v)
                      for u, row in links.items() for v in row)
        choice = min(candidates, default=None)
        if choice is None:
            break
        _, _, u, v = choice
        pairs.append((u, v))
        remaining -= {u} | links[u]
    return tuple(pairs)


def disjoint_count(contacts):
    """Each counted set of four endpoints must have exactly one pairing."""
    seen = set()
    for x, y in combinations(contacts, 2):
        group = frozenset(x+y)
        if len(group) < 4:
            continue
        if group in seen:
            raise ValueError("Alternative pairing on these endpoints")
        seen.add(group)
    return len(seen)


if __name__ == "__main__":
    for chart in (0, 1):
        links = edges(chart)
        pairs = forced_pairs(links)
        print(chart, len(links), len(pairs)+1, disjoint_count(links), pairs)
