"""Two conjugate leaf modes from a single verified vacancy–double service."""

from functools import cache
from itertools import zip_longest
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ....electric import repair_terms, swap_term
from . import fork

# Negative centre, vacancy, double, positive centre. Shortest contacts with
# the charged assignment, breaking ties by arm balance and then vacancy ID.
CASES = ((726, 869, 890, 2080), (1598, 310, 311, 726), (2080, 4263, 4262, 1598))
TIPS = {u: (a, b) for u, a, b in fork.EXPECTED}
VACANT, U, L, DOUBLE = 0, 4, 5, 6


@cache
def wiring():
    w, _ = fork.source()
    return w, fork.graph(w)


@cache
def arms(case):
    a, x, y, b = case
    w, graph = wiring()
    with np.load(fork.JOURNAL, allow_pickle=False) as journal:
        r, f = journal["primary_rows"], journal["electric"]
        for i, j, loads, charges in ((x, y, (0, 1), (0, -3)), (y, x, (2, 1), (-3, 0))):
            slot = int(np.flatnonzero(w["peers"][i] == j).item())
            np.testing.assert_array_equal(r[i, :2], loads)
            np.testing.assert_array_equal(f[i, 5:7], charges)
            if r[i, 4+slot] >> 4 != 1 or f[i, slot] != charges[1]-charges[0]:
                raise ValueError("Missing sharp service or signed write")
    da, db = shortest_path(graph, indices=[a, b], unweighted=True)

    def approach(start, distance):
        route = [start]
        while distance[route[-1]]:
            i = route[-1]
            route.append(min(int(j) for j in w["peers"][i, w["enrolled"][i]]
                             if distance[j] == distance[i]-1))
        return tuple(route)

    left, right = approach(x, da), approach(y, db)
    if len(left)+len(right)-1 != da[b]:
        raise ValueError("Expected a shortest path through the birth")
    return left, right


@cache
def partition(case):
    """Use distance to the birth ends. Equal distances go to the vacancy side."""
    a, x, y, b = case
    _, graph = wiring()
    dx, dy = shortest_path(graph, indices=[x, y], unweighted=True)
    left, right = arms(case)
    domain = dx <= dy
    if not domain[list(left+TIPS[a])].all() or domain[list(right+TIPS[b])].any():
        raise ValueError("A transfer crosses the parked material boundary")
    domain.flags.writeable = False
    return domain


@cache
def drive(case, charged=True):
    """One tuple of directed increments per c3 round, excluding leaf selection."""
    _, x, y, _ = case
    partition(case)
    left, right = arms(case)
    terms = [t for t in repair_terms(VACANT, DOUBLE) if (t.left == L) == charged]
    if (len(terms) != 2 or {t.collar for t in terms} != {(0, -2), (1, -2)}
            or any(2*t.amplitude != (-1 if charged else 1) for t in terms)):
        raise ValueError("Unexpected strict column")
    term = terms[0]
    rounds = [((x, y, term.flux),)]
    for l, r in zip_longest(zip(left, left[1:]), zip(right, right[1:])):
        writes = []
        if l:
            step = swap_term(term.left, VACANT)
            writes.append((l[1], l[0], -step.flux))
        if r:
            step = swap_term(term.right, DOUBLE)
            writes.append((r[0], r[1], step.flux))
        rounds.append(tuple(writes))
    if any(d != (-3 if charged else 0) for row in rounds for _, _, d in row):
        raise ValueError("Wrong orientation along the source path")
    return tuple(rounds)


def verify(collider):
    pairs = []
    for case in CASES:
        left, right = arms(case)
        pairs.append(dict(left=left, right=right, tips=[TIPS[case[0]], TIPS[case[-1]]]))
    result = subprocess.run(
        ["node", str(Path(__file__).with_name("columns.mjs")), str(collider)],
        check=True, stdout=subprocess.PIPE,
        input=json.dumps(dict(edges=[], active=[], pairs=pairs)), text=True,
    )
    for case, records in zip(CASES, json.loads(result.stdout)["pairs"], strict=True):
        expected = [[t.left, t.right, int(2*t.amplitude), *t.collar,
                     *(d for row in drive(case, t.left == L) for _, _, d in row)]
                    for t in repair_terms(VACANT, DOUBLE)]
        if sorted(records) != sorted(expected):
            raise ValueError("OPH and Collider disagree on paired source")


def electric_meter(case, mesh, stepper):
    """Read each writing seam before the write and one round earlier."""
    e, b = np.zeros(mesh.S), np.zeros(mesh.F)
    previous = e.copy()
    touched = set()
    records = []
    for row in drive(case):
        before = e.copy()
        for i, j, d in row:
            lo, hi = sorted((i, j))
            k, = np.flatnonzero((mesh.seam_a == lo) & (mesh.seam_b == hi))
            if k in touched:
                raise ValueError("Two-reading rule requires a fresh link")
            touched.add(k)
            sign = 1 if i == lo else -1
            records.append((i, j, d, sign*previous[k], sign*before[k]))
            e[k] += sign*d
        stepper.step(e, b)
        previous = before
    work = sum(d*(u+v+d) for _, _, d, u, v in records)/36
    total = (e@e+(stepper.area*b)@b-stepper.h*e@(mesh.C@b))/36
    if abs(work-total) > 1e-10:
        raise ArithmeticError("Local meter disagrees with total quadratic work")
    return work, records
