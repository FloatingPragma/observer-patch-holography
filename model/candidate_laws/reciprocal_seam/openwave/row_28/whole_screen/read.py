"""Ratios of measured inverse electric returns and a mean-preserving enlargement."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)

HERE = Path(__file__).resolve().parent


def fractions(matrix):
    """Use four entries per target. Allow independent row and column gains."""
    out = {}
    for i, j, k in permutations(range(3)):
        a = matrix[i, j] * matrix[k, i]
        b = matrix[i, i] * matrix[k, j]
        if not a or not b or a == b:
            raise ValueError("Unresolved area ratio")
        q = Q(a / (a - b))
        if not 0 < q < 1 or out.setdefault(i, q) != q:
            raise ValueError("Incompatible directed ratios")
    return [out[j] for j in range(3)]


def twin(c, extra):
    """Column-by-column identity for all histories on the old ports."""
    w = sum(c.areas)
    assert extra > 0
    n = c.faces
    p = sp.Matrix([sp.Rational(a / w) for a in c.areas])
    C = sp.zeros(len(c.seams), n)
    for j, col in enumerate(c.curl):
        for i, sign in col.items():
            C[i, j] = sign
    # Additional row is a comparison to the old weighted mean.
    D = C.row_join(sp.zeros(C.rows, 1)).col_join(p.T.row_join(sp.Matrix([[-1]])))
    inv = sp.diag(*(1 / sp.Rational(a) for a in [*c.areas, extra]))
    lift = sp.eye(n).col_join(p.T)
    assert D * lift == C.col_join(sp.zeros(1, n))
    row = D[-1:, :] * inv
    assert row * D[:-1, :].T == sp.zeros(1, C.rows)
    mode = Q((row * D[-1:, :].T)[0])
    assert mode == 1 / w + 1 / extra and 0 < mode < 9
    # Unit positive flux on face 1. Return it uniformly outside face 1.
    j = 1
    a = c.areas[j]
    edge, orientation = next(iter(c.curl[j].items()))
    assert a == 1
    readings = []
    for scope in (w, w + extra):
        field = [1 / a if i == j else -1 / (scope - a) for i in range(n)]
        field.append(Q(0) if scope == w else -1 / (scope - a))
        assert sum(x * y for x, y in zip(field, [*c.areas, extra], strict=True)) == 0
        change = Q(orientation * (D[edge, :] * sp.Matrix(field))[0] / 3)
        assert change == (1 / a + 1 / (scope - a)) / 3
        readings.append(change)
    return dict(
        extra=str(extra),
        old_faces=n,
        old_ports=C.rows,
        extra_eigenvalue=str(mode),
        test_edge=list(c.seams[edge]),
        old_then_extended=list(map(str, readings)),
        absolute_gap=str(abs(readings[0] - readings[1])),
    )


def result():
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest() == loop.MANIFEST
    )
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    archive = HERE.parent / "redistribution" / "record.json"
    raw = json.loads(archive.read_bytes())
    assert raw["manifest"] == loop.MANIFEST
    J = sp.Matrix([[sp.Rational(x) for x in row] for row in raw["response"]])
    f = fractions(J)
    assert f == [a / sum(c.areas) for a in c.areas[:3]]
    assert f == fractions(sp.diag(7, -2, 3) * J * sp.diag(-4, 5, 11))
    # Third launch is the sum of all remaining faces. Its electric contrast
    # is the negative sum of the first two. No extra measured channel.
    aliases = sp.Matrix([[1, 0, -1], [0, 1, -1], [0, 0, 0]])
    groups = fractions(aliases.T * J * aliases)
    assert sum(groups) == 1 and groups[:2] == f[:2]
    local = HERE.parent / "redistribution" / "local" / "record.json"
    data = json.loads(local.read_bytes())
    cols, counts, _ = loop.survey.restore()
    for i, z in zip((1, 2, 5), data["columns"][:3], strict=True):
        assert (i, counts[i], len(cols[i])) == (z["face"], z["corners"], z["seams"])
    return dict(
        release="20261203-electric-seams-v1",
        complete_manifest_sha256=loop.MANIFEST,
        redistribution_sha256=sha256(archive.read_bytes()).hexdigest(),
        local_sha256=sha256(local.read_bytes()).hexdigest(),
        level202_manifests=loop.local()["manifests"],
        incident=list(map(str, f)),
        grouped=list(map(str, groups)),
        enlarged=twin(c, Q(160)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(result(), indent=2))
