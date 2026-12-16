"""Three visits suffice if the exterior observers keep selected launch readings."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from . import hidden_face as hf

OUT = Path(__file__).with_suffix(".json")


def ports(panel):
    """Subtract a gradient from a sum of four oriented loops. Check every dart."""
    home = panel.faces["homes"]
    phi = {
        home[h]: n for h, n in zip("ABCDEHKL", (21, 8, 6, 4, 5, -1, -3, 1), strict=True)
    }
    phi.update(
        {
            1597177785: -1,
            1597177786: -16,
            1597177765: 14,
            1597177770: -14,
            1597177789: -14,
        }
    )
    graph = panel.chart
    coeff = defaultdict(int)
    for f, weight in (
        (panel.left, -13),
        (panel.right, 1),
        (panel.hidden, -2),
        (panel.outer, 14),
    ):
        assert graph.area[f] == 1
        for edge in graph.boundary[f]:
            hf.add(coeff, edge, weight)
    for u, w in phi.items():
        for v in graph.rows[u]:
            if v > 0:
                assert u in graph.rows[v]
                hf.add(coeff, (u, v), -w)
    taps = {edge: coeff[edge] for edge in hf.LINKS if coeff[edge]}
    assert all(not c or e in taps or e[::-1] in taps for e, c in coeff.items())
    return taps, phi


def first_score(panel, electric, charges):
    taps, phi = ports(panel)
    return F(
        sum(w * electric[e] for e, w in taps.items())
        + sum(w * charges[v] for v, w in phi.items()),
        9,
    )


def later_score(panel, rows):
    first, second, third = rows
    z = panel.differences(second)
    return (
        2 * sum(panel.forms(i, z)[4] for i in panel.sides)
        + 22 * first[hf.YX]
        + 14 * second[hf.YX]
        + 36 * third[hf.YX]
    )


def infer(panel, rows, electric, charges, jumps=None):
    """Opposite threes only. Infer the four endpoint charges from the currents."""
    j, k = map(F, jumps if jumps is not None else panel.infer([*rows, [0]])[:2])
    if abs(j) != 3 or k != -j:
        raise ValueError("require opposite jumps of magnitude three")
    q = dict(charges)
    for (a, b), jump in zip(panel.pairs, (j, k), strict=True):
        q[a], q[b] = min(-jump, 0), min(jump, 0)
    delta = first_score(panel, electric, q) + later_score(panel, rows) - 28 * j / 9
    return hf.pw.CHI * j * delta


def exterior(panel, name, first):
    original = hf.initial(panel, name)
    taps, phi = ports(panel)
    active = set().union(*panel.pairs)
    q = {
        v: sum(original[v, u] for u in panel.chart.rows[v] if u > 0)
        for v in phi
        if v not in active
    }
    return {edge: original[edge] + first[hf.LINKS.index(edge)] for edge in taps}, q


def audit(panel):
    """Pull back both current readings and the work row to individual increments."""
    rows = [[F()] * len(hf.LINKS) for _ in range(3)]
    support, known = [], []
    norms = [F()] * 3
    for row in rows:
        selected, fixed = [], []
        for i in range(len(row)):
            row[i] = F(1)
            col = (*panel.infer([*rows, [0]])[:2], later_score(panel, rows))
            row[i] = F()
            if any(col):
                selected.append(i)
            if col[2]:
                fixed.append(i)
            norms = [a + abs(b) for a, b in zip(norms, col, strict=True)]
        support.append(selected)
        known.append(fixed)
    return dict(with_jumps=known, without_jumps=support, l1=list(map(str, norms)))


def report():
    panel = hf.Panel()
    taps, phi = ports(panel)
    cases = {}
    for name, offset in (("I", 0), ("II", 0), ("I", 3)):
        rows, work = hf.replay(panel, name, start=offset)
        electric, q = exterior(panel, name, rows[0])
        result = infer(panel, rows[:3], electric, q)
        assert result == work
        cases[f"{name} b={offset}"] = dict(
            first_absolute=list(map(str, electric.values())),
            charges=list(map(str, q.values())),
            jumps=list(map(str, panel.infer([*rows[:3], [0]])[:2])),
            later=str(later_score(panel, rows[:3])),
            work=str(work),
        )
    return dict(
        release=panel.faces["release"],
        manifests=panel.faces["runs"],
        first=[[a, b, w] for (a, b), w in taps.items()],
        increments=audit(panel),
        exterior=[[v, phi[v]] for v in q],
        inferred=[[v, phi[v]] for pair in panel.pairs for v in pair],
        cases=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
