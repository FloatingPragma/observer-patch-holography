"""Minimum number of pair slopes for one trace on the ten 1235 markers."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
import json
from pathlib import Path

from flint import fmpq, fmpz_mat
import numpy as np

from . import survey_rank as sr

OUT = Path(__file__).with_suffix(".json")
NAMES = sr.ALL


@cache
def columns():
    """Equilibrium at every point, followed by the six curvature coefficients."""
    x = {a: v.tolist() for a, (_, v) in sr.points().items()}
    rows = {}
    for i, j in combinations(NAMES, 2):
        d = np.subtract(x[i], x[j])
        v = np.cross(x[i], x[j])
        r = np.zeros((10, 3), dtype=int)
        r[NAMES.index(i)] = d
        r[NAMES.index(j)] = -d
        rows[i + j] = r.ravel().tolist() + [int(v[k] * v[h]) for k, h in sr.PARTS]
    return rows


@cache
def stars():
    """Only coplanar triples with no parallel pair allow three nonzero forces."""
    p = sr.points()
    choices = {a: [] for a in NAMES}
    for i in NAMES:
        for nb in combinations(NAMES.replace(i, ""), 3):
            a, b, c = (p[j][1] - p[i][1] for j in nb)
            d = np.cross(a, b)
            assert d.any() or np.cross(a, c).any()  # no four collinear
            if d.any() and d @ c == 0 and np.cross(a, c).any() and np.cross(b, c).any():
                choices[i].append(frozenset(nb))
    return choices


def graphs(active):
    """Complete the edges outside the selected degree-three stars freely."""
    count = 4 * len(active) - 30
    pool = set(active)
    options = {i: [x for x in stars()[i] if x <= pool] for i in active}
    for subset in combinations(active, count):
        marked = sorted(subset, key=lambda i: len(options[i]))
        # Index each star by its already chosen neighbours.
        lookup = {i: defaultdict(list) for i in marked}
        for t, i in enumerate(marked):
            for q in options[i]:
                lookup[i][q.intersection(marked[:t])].append(q)
        free = pool.difference(marked)
        internal = [
            i + j for i, j in combinations(active, 2) if i in free and j in free
        ]
        selected = {}

        def visit(t):
            if t == count:
                if any(
                    sum(i in q for q in selected.values()) + len(free) - 1 < 3
                    for i in free
                ):
                    return
                edges = internal.copy()
                for i, q in selected.items():
                    for j in q:
                        if j in free or i < j:
                            edges.append(
                                i + j if NAMES.index(i) < NAMES.index(j) else j + i
                            )
                yield tuple(sorted(edges))
                return
            i = marked[t]
            prior = frozenset(j for j, r in selected.items() if i in r)
            for q in lookup[i].get(prior, ()):
                selected[i] = q
                yield from visit(t + 1)
                del selected[i]

        yield from visit(0)


def minimum(edges):
    """Exact joint support of the two rational targets, or zero if infeasible."""
    rows = [columns()[e] for e in edges]
    for diagonal in (True, False):
        rows.append([0] * 30 + [int((i == j) == diagonal) for i, j in sr.PARTS])
    m, _, rk = fmpz_mat(rows).transpose().rref()
    n = len(edges)
    if not any(m[rk - 1, j] for j in reversed(range(n))):
        return 0
    assert n - rk in (0, 1)
    a = m.tolist()[:rk]
    if n == rk:
        return sum(any(row[-2:]) for row in a)
    # The free edge has (D,E)=(s,t). Every other variable edge can vanish
    # at just one pair (s,t). Equal rational pairs give simultaneous zeros.
    pivots = {next(j for j, x in enumerate(row) if x) for row in a}
    (j,) = set(range(n)) - pivots
    zeros = Counter({(fmpq(0), fmpq(0)): 1})
    fixed = 0
    for row in a:
        if row[j]:
            zeros[(fmpq(row[-2], row[j]), fmpq(row[-1], row[j]))] += 1
        elif not any(row[-2:]):
            fixed += 1
    return n - fixed - max(zeros.values())


def census(n):
    """Count supersets with multiplicity, including the best support in each."""

    bins = Counter()
    for nodes in combinations(NAMES, n):
        if n <= 7:
            bins[minimum(tuple(map("".join, combinations(nodes, 2))))] += 1
        else:
            for edges in graphs(nodes):
                bins[minimum(edges)] += 1
    assert all(k == 0 or k >= 16 for k in bins)
    return {str(k) if k else "infeasible": v for k, v in sorted(bins.items())}


def report():
    counts = {str(n): census(n) for n in range(6, 11)}
    assert counts["7"]["16"] > 0
    return dict(
        manifest=json.loads(sr.pv.guide.guide.OUT.read_text())["manifest"],
        markers=NAMES,
        convention="shared slot",
        minimum=16,
        panels=counts,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
