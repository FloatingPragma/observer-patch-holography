"""Exact geometric and individual-leg ranks for the three-home registration."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import three_homes as homes

OUT = Path(__file__).with_suffix(".json")
BASE = [(i, j, k + 5, k + 11) for k, (i, j) in enumerate(homes.curv.PAIRS)]
NEW = BASE[:-1] + [(8, 9, 5, 11)]
SCALAR = [BASE[i] for i in (0, 1, 3)]


def registration():
    data = homes.screen_inputs.read()
    saved = json.loads(homes.OUT.read_text())
    assert saved["extract"] == homes.screen_inputs.EXTRACT
    assert saved["registration"] == homes.screen_patch.PIN
    reports, pairs = saved["reports"], saved["receivers"]
    ix = [data["ids"].index(k) for k in reports]
    assert [sorted(pair) for pair in pairs] == [data["pairs"][k] for k in ix]
    routes = {j: path for j, *path in data["routes"]}
    assert np.array_equal(
        [[routes[i] for i in p] for p in pairs],
        homes.screen_counts.terminal_counts(data)[ix],
    )
    coords = homes.screen_area.lattice(data)[0][ix]
    return coords - coords[0], pairs


def chord(i, j):
    return tuple(sorted((i, j)))


def rows(panel):
    out = []
    for a, b, c in [(1, -1, 1), (4, 8, -2)]:
        for x, y, p, h in panel:
            z = p if a == 1 else h
            out.append(
                {
                    chord(0, x): a,
                    chord(0, y): a,
                    chord(0, z): b,
                    chord(x, y): -1,
                    chord(x, z): c,
                    chord(y, z): c,
                }
            )
    return out


def edges(panel):
    return sorted(set().union(*rows(panel)))


def legs(pairs, es):
    """One freely varying number per noncoincident unordered leg."""
    terms = [
        [chord(x, y) for x, y in zip(pairs[i], pairs[j], strict=True) if x != y]
        for i, j in es
    ]
    end = sorted(set().union(*terms))
    return end, sp.Matrix([[t.count(e) for e in end] for t in terms])


def wedge(x, es):
    w = np.array([np.cross(x[i], x[j]) for i, j in es])
    return sp.Matrix(
        [[a * a, b * b, c * c, 2 * a * b, 2 * a * c, 2 * b * c] for a, b, c in w]
    )


def compatibility(x, m, es):
    # k ordering xx, yy, zz, xy, xz, yz in scaled wedge coordinates.
    # Arbitrary velocity absorbs units, axis factors, and common constants.
    v = sp.zeros(len(es), 3 * len(x))
    for r, (i, j) in enumerate(es):
        for k, d in enumerate(x[i] - x[j]):
            v[r, 3 * i + k] = int(d)
            v[r, 3 * j + k] = -int(d)
    a = m.row_join(v)
    null = a.T.nullspace()
    if not null:
        return []
    constraints = sp.Matrix.hstack(*null).T * wedge(x, es)
    rr, piv = constraints.rref()
    coeff = rr[: len(piv), :]
    assert all(value.is_Integer for value in coeff)
    return [[int(v) for v in row] for row in coeff.tolist()]


def report(x, pairs, panel):
    for a, b, p, h in panel:
        assert np.array_equal(x[a] + x[b], x[p]) and np.array_equal(x[p], -2 * x[h])
    q = wedge(x, [(a, b) for a, b, _, _ in panel]) / 16
    es = edges(panel)
    names, m = legs(pairs, es)
    r = sp.Matrix([[w.get(e, 0) for e in es] for w in rows(panel)]) * m
    a, b = r[: len(panel), :], r[len(panel) :, :]
    tests = (2 * a + b).rank()
    return dict(
        placements=len(set().union(*es)),
        chords=len(es),
        legs=len(names),
        geometric_rank=q.rank(),
        determinant_abs=int(abs(q.det())) if q.is_square else None,
        additive_ranks=[a.rank(), b.rank(), r.rank()],
        check_rank=tests,
        after_check=r.rank() - tests,
        curvature_constraints=compatibility(x, m, es),
    )


def extra(pairs):
    before, _ = legs(pairs, edges(BASE))
    after, _ = legs(pairs, edges(NEW))
    ports, areas = homes.field.chart()
    g = homes.gram(ports)
    out = []
    for i, j in sorted(set(after) - set(before)):
        t, peak, b = homes.launch(i, [j], ports, areas, g)[j]
        assert homes.launch(j, [i], ports, areas, g)[i] == (
            t,
            peak,
            [list(row) for row in zip(*b, strict=True)],
        )
        out.append([i, j, t, str(peak)])
    return out


def receipt():
    x, pairs = registration()
    all_edges = list(combinations(range(len(pairs)), 2))
    _, m = legs(pairs, all_edges)
    return dict(
        manifest=homes.screen_inputs.MANIFEST,
        source=homes.screen_inputs.EXTRACT,
        scalar=report(x, pairs, SCALAR),
        original=report(x, pairs, BASE),
        replacement=report(x, pairs, NEW),
        new_chords=sorted(set(edges(NEW)) - set(edges(BASE))),
        supplemental_taps=extra(pairs),
        hypothetical_all_136_constraints=compatibility(x, m, all_edges),
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
