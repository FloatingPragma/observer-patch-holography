"""Closed electric sums on the measured four-word support of the Q release."""

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

from . import q_release as qr

OUT = Path(__file__).with_suffix(".json")


def rim(graph, homes, region):
    sites = {homes[key] for key in region}
    return sorted(
        (a, b) for a in sites for b in graph.rows[a] if b > 0 and b not in sites
    )


def value(edges, field):
    return sum(field[edge] for edge in edges)


def read(cuts, field):
    b, c, ac, bc = (value(cuts[key], field) for key in ("B", "C", "AC", "BC"))
    return (-(ac + 2) / 4, (bc + 2) / 4), ((b - c) / 4, (b + c + 2) / 4)


def witnesses(graph, h):
    """Three separate exterior legs to K and the other bypass from A to D."""
    paths = [
        [h["A"], h["G"], 1597177765, h["Y"], h["K"]],
        [h["B"], h["K"]],
        [h["D"], h["L"], 1597177785, h["K"]],
        [h["A"], h["J"], 1597177456, 1597177412, 1597177415, h["F"], h["E"], h["D"]],
    ]
    used = {frozenset((h[a], h[b])) for a, b in ("AB", "BC", "CD")}
    for path in paths:
        for u, v in itertools.pairwise(path):
            assert v in graph.rows[u] and u in graph.rows[v]
            assert frozenset((u, v)) not in used
            used.add(frozenset((u, v)))
    return paths


def report():
    p, h, panel, ids = qr.apparatus()
    g = p.chart
    cuts = {key: rim(g, h, key) for key in ("AC", "BC", "B", "C")}
    _, ab, cd = panel.edges
    f1, f3 = g.index[ab[::-1]], g.index[ab]
    assert cd in g.boundary[f3]
    assert {frozenset(d) for d in g.boundary[f1]} & {
        frozenset(d) for d in g.boundary[f3]
    } == {frozenset(ab)}
    q = tuple(p.reg["panels"]["Q"]["tap"])
    bk = (h["B"], h["K"])
    rows = {}
    for idx, word in enumerate(panel.words):
        label = "".join(a for a in "ABCD" if word[panel.owners.index(h[a])] == 5)
        e = qr.sharp(h, panel, idx, False)
        direct, small = read(cuts, e)
        assert all(F(z).denominator == 1 for z in (*direct, *small))
        rows[label] = {
            "direct": list(map(int, direct)),
            "compact": list(map(int, small)),
        }
        if idx in ids:
            first = qr.fb.step(g, (e, [F()] * len(g.area)))
            assert direct == small == (9 * first[0][q] / 2, (9 * first[0][bk] + 13) / 4)
            assert direct == (-(e[ab] + e[cd]) / 4, (e[cd] - e[ab]) / 4)
            assert read(cuts, first[0]) == (direct, small)
            rows[label]["Q1_BK1"] = [str(first[0][q]), str(first[0][bk])]
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "homes": {key: h[key] for key in "ABCD"},
        "cuts": {name: [list(edge) for edge in edges] for name, edges in cuts.items()},
        "paths": witnesses(g, h),
        "control_faces": [f1, f3],
        "material_two": list(qr.NAMES),
        "words": rows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
