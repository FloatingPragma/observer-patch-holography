"""What spatial couplings do the delivered sums force on a shuffled local panel?"""

from fractions import Fraction as Q
from hashlib import sha256
import json
from random import Random

from flint import fmpz_mat
import numpy as np

from .. import law
from ..analysis import hops
from ..run import targets
from ..screen import Screen
from .field import Patch

ROOT = 1022


class Fits:
    """All rational linear forecasts, with no regularization or tie breaking."""

    def __init__(self, rows):
        reduced, scale, rank = fmpz_mat(rows).rref()
        self.rows = reduced.tolist()[:rank]
        self.scale = int(scale)
        self.pivots = [next(i for i, v in enumerate(row) if v) for row in self.rows]
        size = len(rows[0]) - 1
        if size in self.pivots:
            raise ValueError("The training rows are inconsistent")
        self.free = sorted(set(range(size)) - set(self.pivots))
        self.fixed = {
            i: Q(int(row[-1]), self.scale)
            for i, row in zip(self.pivots, self.rows, strict=True)
            if not any(row[j] for j in self.free)
        }

    def accepts(self, row):
        """Membership of the augmented row in the span of the training rows."""
        return all(
            sum(
                row[i] * basis[j]
                for i, basis in zip(self.pivots, self.rows, strict=True)
            )
            == self.scale * row[j]
            for j in self.free + [len(row) - 1]
        )


def records(screen, seed, reverse, rule):
    """Stream the two executions and keep the raw sums and initial words."""
    op = law.opening(screen, seed)
    target = targets(screen, rule)
    root = 7 if reverse else 0
    rank = np.arange(screen.n_corners)[::-1] if reverse else None
    signs, _, counts = law.settle_one_by_one(screen, op, target, root=root, rank=rank)
    check, _, other = law.settle(screen, op, target, root=root, rank=rank)
    assert np.array_equal(signs, check) and np.array_equal(counts, other)
    wiring = law.wiring(screen, signs)
    words = law.start(screen, counts).ravel().tolist()
    state = law.start(screen, other.astype(object))
    digest = sha256()
    sums = []
    for t in range(88):
        words = law.step_one_by_one(*wiring, words)
        state = law.step(screen, check, state)
        arrivals = np.asarray(words, dtype=object).reshape(-1, 3)
        assert np.array_equal(arrivals, state)
        if t == 0:
            first = arrivals
        sums.append(arrivals.sum(axis=1))
        digest.update((json.dumps(words, separators=(",", ":")) + "\n").encode())
    return np.array(sums, dtype=object), first, digest.hexdigest()


def design(centre, others):
    """Columns are centre lags -4 through +3, then the anonymous neighbours."""
    return [
        centre[t - 4 : t + 4].tolist() + others[t].tolist() + [centre[t + 4]]
        for t in range(4, 84)
    ]


def infer(s, sums, h):
    panel = [int(i) for i in np.flatnonzero(hops(s, [h]) <= 5) if i != h]
    Random(14130165 + h).shuffle(panel)
    rows = design(sums[:, h], sums[:, panel])
    fits = Fits(rows[:64])
    links = {panel[i - 8]: v for i, v in fits.fixed.items() if i >= 8 and v}
    held = rows[64:]
    assert all(fits.accepts(row) for row in held)
    assert not any(fits.accepts(row[:-1] + [row[-1] + 1]) for row in held)
    return links, dict(
        variables=len(rows[0]) - 1,
        free=len(fits.free),
        forced_zero=sum(v == 0 for i, v in fits.fixed.items() if i >= 8),
        held=len(held),
    )


def trial(seed, reverse, rule):
    s = Screen(4)
    sums, first, digest = records(s, seed, reverse, rule)
    graph = {}
    info = {}
    graph[ROOT], info[ROOT] = infer(s, sums, ROOT)
    for h in sorted(graph[ROOT]):
        graph[h], info[h] = infer(s, sums, h)
    rim = set(graph[ROOT])
    edges = {h: rim.intersection(graph[h]) for h in rim}
    seen = set()
    todo = [min(rim)] if rim else []
    while todo:
        h = todo.pop()
        if h not in seen:
            seen.add(h)
            todo.extend(edges[h] - seen)
    cycle = len(seen) == 6 == len(rim) and all(len(v) == 2 for v in edges.values())
    reciprocal = bool(rim) and all(
        graph[j].get(h) == w
        for h, row in graph.items()
        for j, w in row.items()
        if j in graph
    )
    aligned = cycle and all(
        graph[h][j] * graph[ROOT][h] * graph[ROOT][j] == (-16) ** 3
        for h in rim
        for j in edges[h]
    )
    chart = 0
    for h in graph:
        p = Patch(s, h, 0, first)
        chart += graph[h] == {int(j): -16 * g for j, g in p.ring}
    return dict(
        raw_sha256=digest,
        root=ROOT,
        ring=sorted(rim),
        root_coefficients={str(k): str(v) for k, v in sorted(graph[ROOT].items())},
        cycle=cycle,
        reciprocal=reciprocal,
        aligned=aligned,
        matched_charts=chart,
        panels={str(h): info[h] for h in sorted(info)},
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return {
        "first": trial(14130163, False, "hinge"),
        "reversed": trial(14130164, True, "hinge"),
        "flat": trial(14130163, False, "flat"),
    }


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
