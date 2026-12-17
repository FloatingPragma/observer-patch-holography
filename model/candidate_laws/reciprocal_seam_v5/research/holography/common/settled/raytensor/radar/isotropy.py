"""Point test for one clock per frame. Uses the registered velocities only."""

import json
import sys
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import sympy as s

from .. import panel

# The first column of each frame is the overlap with the rest frame.
DESIGN = {
    0: ("X", "Y", "Z", "XY", "XZ", "YZ"),
    1: ("X", "Y", "Z", "XY", "XZ", "YZ"),
    4: ("Y", "X", "Z", "XZ", "YZ"),
    8: ("XZ", "X", "Y", "XY"),
    9: ("YZ", "X", "Y"),
}
ETA = s.diag(-1, 1, 1, 1)
PLANES = tuple(combinations(range(4), 2))
KEYS = tuple(combinations_with_replacement(range(6), 2))
BIANCHI = s.Matrix([[{(0, 5): 1, (1, 4): -1, (2, 3): 1}.get(key, 0) for key in KEYS]])
ROUND = s.Matrix([ETA[PLANES[i][0], PLANES[i][0]] if i == j else 0 for i, j in KEYS])


@cache
def rows():
    registrations = panel.settings()
    readings = {}
    for index in DESIGN:
        n = s.Matrix(registrations[index].normal)
        w = n[1:, :]
        triad = w.T.col_join(s.eye(3) + w * w.T / (n[0] + 1))
        change = n.row_join(triad)
        assert change.T * ETA * change == ETA
        for label in DESIGN[0]:
            v = sum((triad[:, "XYZ".index(axis)] for axis in label), s.zeros(4, 1))
            norm = (v.T * ETA * v)[0]
            assert norm == len(label)
            bivector = n * v.T - v * n.T
            plane = [bivector[i, j] for i, j in PLANES]
            readings[index, label] = s.Matrix(
                [[-(1 if i == j else 2) * plane[i] * plane[j] / norm for i, j in KEYS]]
            )
        anchor = DESIGN[index][0]
        assert readings[index, anchor] == readings[0, anchor]
    return readings


def matrix(differences):
    entries = [BIANCHI]
    for index, labels in DESIGN.items():
        shared = rows()[index, labels[0]]
        if index == 0:
            entries.append(shared)
        for label in labels[1:]:
            row = rows()[index, label]
            entries.append(row - shared if differences else row)
    return s.Matrix.vstack(*entries)


def row_norm(a):
    return max(sum(abs(x) for x in row) for row in a.tolist())


def decode(samples):
    """Exact directional samples indexed by (frame, bearing).

    Returns curvature times rest-clock scale squared, and squared relative
    rates in frame order. No caller-supplied scale or shared time zero.
    """
    values = [s.Integer(0)]
    rates = {}
    for index, labels in DESIGN.items():
        label = labels[0]
        common = s.sympify(samples[0, label])
        if common == 0:
            raise ValueError(
                "Vanishing shared plane. Change basis or bound it separately."
            )
        factor = s.sympify(samples[index, label]) / common
        if factor <= 0:
            raise ValueError("One boost plane has inconsistent signs.")
        rates[index] = factor
        for name in labels[int(index != 0) :]:
            values.append(samples[index, name] / factor)
    return matrix(False).inv() * s.Matrix(values), rates


def report():
    direct = matrix(False)
    delta = matrix(True)
    assert direct.rank() == delta.rank() == 21
    assert delta * ROUND == s.Matrix([0, 1] + [0] * 19)
    profile = []
    partial = BIANCHI
    for index in DESIGN:
        shared = rows()[index, DESIGN[index][0]]
        for d in DESIGN[0]:
            partial = partial.col_join(rows()[index, d] - shared)
        profile.append(partial.rank())
    assert partial.nullspace() == [ROUND]
    return {
        "kind": "Exact test of geometry with supplied frame registration",
        "design": {str(i): list(names) for i, names in DESIGN.items()},
        "samples": sum(map(len, DESIGN.values())),
        "anisotropy_rank_including_cyclic": profile,
        "cyclic_and_20_determinant": str(direct.det()),
        "cyclic_reference_and_differences_determinant": str(delta.det()),
        "calibrated_row_bound": str(row_norm(direct.inv()[:, 1:])),
        "residual_row_bound": str(row_norm(delta.inv()[:, 2:])),
    }


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".json")
    answers = report()
    if "--write" in sys.argv:
        path.write_text(json.dumps(answers, indent=2) + "\n")
    assert answers == json.loads(path.read_text())
    print(answers)
