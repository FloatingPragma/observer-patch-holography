"""Certify an electric work bound using receiver distances on uncharged links."""

from collections import deque
from itertools import product
import json

from . import source as s


def ranges(wiring, start):
    """Minimum handoffs, measured by flooding distinct booked neighbour links."""
    peers = {}
    for a, b in wiring:
        peers.setdefault(a, []).append(b)
    queue = deque([start])
    seen = {start: 0}
    while queue:
        a = queue.popleft()
        for b in peers[a]:
            if b not in seen:
                seen[b] = seen[a]+1
                queue.append(b)
    return seen


def certificate(fields, hops, minus, plus):
    """A signed divergence witness for a terminal lower pair from an empty graph."""
    if s.divergence(fields) != {minus: -3, plus: 3}:
        raise ValueError("Additional source or wrong orientation")
    if any(v % 3 for v in fields.values()):
        raise ValueError("Flux residue changed")
    if hops[minus] != 0 or any(abs(hops[i]-hops[j]) > 1 for i, j in fields):
        raise ValueError("Invalid handoff count")
    flow = sum(f*(hops[i]-hops[j]) for (i, j), f in fields.items())
    cost = sum(f**2 for f in fields.values())
    if flow != 3*hops[plus] or cost < 3*flow:
        raise ArithmeticError("Cut inequality failed")
    return cost


def run():
    links = s.waves.wiring(False)
    internal = s.blank(None)
    restricted = {a: links[a] for edge in internal for a in (edge, edge[::-1])}
    rows = []
    for i, j in product(range(len(s.LEFT)), range(len(s.RIGHT))):
        x, y = s.LEFT[i], s.RIGHT[j]
        fields = s.positions(None, -3, i, j)
        path, all_links = [ranges(graph, x) for graph in (restricted, links)]
        cost = certificate(fields, all_links, x, y)
        if cost != 9*path[y] or all_links[y] > path[y]:
            raise ArithmeticError("Actual path payment")
        rows.append(dict(holders=[x, y], restricted=path[y], full=all_links[y],
                         square_cost=cost))
    return dict(manifest_sha256=s.waves.step.PIN, rows=rows)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
