"""Determine the interior from the paid paths alone and the supplied refined mesh."""

from collections import defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GUIDE = (
    HERE.parents[6] / "openwave/spin_order/charge_turns/two_apertures/orbit/enclosed"
)


def enclosed_corners(records):
    arms = []
    for key in ("148/1/1/1", "138/1/1/1"):
        events = records["results"][key]["events"]
        path = [events[0][0]]
        for payer, recipient, _issue, _receipt in events:
            assert payer == path[-1]
            path.append(recipient)
        assert path[:2] == [158, 155] and path[-2:] == [170, 237]
        arms.append([station // 2 for station in path[1:-1]])
    first, second = arms
    cycle = first + second[-2:0:-1]
    assert len(set(cycle)) == len(cycle) == 46

    # All visited homes have the same 197 leading child-0 refinements of
    # the first base face. Their last five digits address this one triangle.
    assert all(0 <= home < 4**5 for home in cycle)
    geometry = run_path(str(GUIDE / "contours.py"))
    triangles = geometry["mesh"](5)[: 4**5]
    neighbours, edges = geometry["adjacency"](triangles)
    cut = set()
    for h, k in zip(cycle, cycle[1:] + cycle[:1]):
        crossed = tuple(sorted(set(triangles[h]).intersection(triangles[k])))
        assert len(crossed) == 2 and set(edges[crossed]) == {h, k}
        cut.add(crossed)

    outside = set()
    traversable = defaultdict(set)
    for (a, b), incident in edges.items():
        if len(incident) == 1:
            outside.update((a, b))
        if (a, b) not in cut:
            traversable[a].add(b)
            traversable[b].add(a)
    todo = deque(outside)
    while todo:
        v = todo.popleft()
        for w in traversable[v] - outside:
            outside.add(w)
            todo.append(w)
    inside = neighbours.keys() - outside
    assert {edge for edge in edges if (edge[0] in inside) != (edge[1] in inside)} == cut
    assert len(inside) == 23 and all(len(neighbours[v]) == 6 for v in inside)
    internal = sum(a in inside and b in inside for a, b in edges)
    assert internal == 46 and sum(
        len(neighbours[v]) for v in inside
    ) - 2 * internal == len(cut)
    return len(inside), len(cut)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    corners, sides = enclosed_corners(records)
    print(
        f"The {sides}-contact loop encloses {corners} six-valent corners and no five-valent corners."
    )
