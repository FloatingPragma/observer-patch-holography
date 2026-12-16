"""Count distinct scheduled records between two appointments of one home."""

from collections import Counter
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx

from . import probe_guide as guide

OUT = Path(__file__).with_suffix(".json")
SITES = tuple(range(1, 7)) + (0,)  # X last


def extend(homes, contacts):
    """One continuing write at each holder, including a wait."""
    return homes.union(*(set(edge) for edge in contacts if homes.intersection(edge)))


def counts(cal, centre, lo, hi):
    """Forward and backward dependency closure, endpoints inclusive."""
    future = [{centre}]
    past = [{centre}]
    for t in range(lo, hi):
        future.append(extend(future[-1], cal[t % len(cal)]))
        past.append(extend(past[-1], cal[(hi - 1 - t + lo) % len(cal)]))
    visits = Counter()
    for left, right in zip(future, reversed(past), strict=True):
        visits.update(left & right)
    return [visits[k] for k in SITES]


def predicted(cal, root, lo, hi):
    """A tree path needs one distinct chance per edge on the way out and back."""
    graph = nx.Graph(e for layer in cal for e in layer)
    assert nx.is_tree(graph)
    result = []
    for destination in SITES:
        if destination == root:
            result.append(hi - lo + 1)
            continue
        path = nx.shortest_path(graph, root, destination)
        first = set(path[:2])
        visits = sum(any(set(e) == first for e in cal[t % 3]) for t in range(lo, hi))
        result.append(3 * max(0, visits - len(path) + 1))
    return result


def survey(cal, root):
    rows = []
    for periods in range(7):
        arms = [counts(cal, root, lo, lo + 3 * periods) for lo in (54, 55, 56)]
        assert arms[0] == arms[1] == arms[2]
        rows.append(sum(arms[0]))
    slopes = [(b - a) // 3 for a, b in pairwise(rows)]
    shells = [b - a for a, b in pairwise(slopes)]
    return dict(inclusive=rows, cumulative=slopes, outer_shells=shells)


def report():
    sheet = guide.registration()["1235"]
    _, cal, _, _ = guide.open_guide(sheet, [3], [1])
    assert len(cal) == 3
    for root in SITES:
        for lo in (54, 55, 56):
            for length in range(19):
                assert counts(cal, root, lo, lo + length) == predicted(
                    cal, root, lo, lo + length
                )
    radii = [3, 4, 5]
    phases = [[sum(counts(cal, 0, t - r, t + r)) for r in radii] for t in (62, 63, 64)]
    avg = [sum(col) // 3 for col in zip(*phases, strict=True)]
    assert phases[1] == [10, 21, 23] and avg == [10, 18, 28]
    return dict(
        manifest=json.loads(guide.guide.OUT.read_text())["manifest"],
        names=[*sheet[0], sheet[1][3, 0][0]],
        calendar=cal,
        X=dict(radii=radii, centres=[62, 63, 64], totals=phases, average=avg),
        matched={str(k or "X"): survey(cal, k) for k in (0, 3, 4)},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
