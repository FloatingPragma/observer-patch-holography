"""Which 1235 markers can separate spatial curvature from arbitrary motion?"""

from functools import cache
from itertools import combinations, combinations_with_replacement
import json
from math import sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from . import path_volume as pv

OUT = Path(__file__).with_suffix(".json")
H = 1 / sqrt(5)
ALL = "123456XYWZ"
PARTS = tuple(combinations_with_replacement(range(3), 2))
DIAG = sp.Matrix([[1, 0, 0, 1, 0, 1]])
OFF = sp.Matrix([[0, 1, 1, 0, 1, 0]])


@cache
def points():
    sheet = pv.guide.registration()["1235"]
    x = pv.coordinates(sheet)
    extra = dict(X=3, Y=2, W=4, Z=5)
    result = {str(i + 1): (owner, x[i]) for i, owner in enumerate(sheet[0])}
    bank = {
        port: sign * axis
        for sign, triad in zip((1, -1), pv.guide.guide.AXES, strict=True)
        for port, axis in zip(triad, np.eye(3, dtype=int), strict=True)
    }
    for name, i in extra.items():
        owner, _, _, port = sheet[1][i, 0]
        result[name] = (owner, x[i - 1] + bank[port])
    assert np.array_equal(result["X"][1], x[6])
    return result


@cache
def system(names):
    x = np.stack([points()[k][1] for k in names])
    xs = sp.Matrix(np.column_stack([np.ones(len(x), dtype=int), x]))
    assert xs.rank() == 4
    basis = sp.Matrix.hstack(*xs.T.nullspace())
    edges = list(combinations(range(len(x)), 2))
    v = np.cross(x[[i for i, _ in edges]], x[[j for _, j in edges]])
    quad = sp.Matrix(np.stack([v[:, a] * v[:, b] for a, b in PARTS], axis=1))
    mix = sp.Matrix(
        [
            [basis[i, a] * basis[j, b] + basis[i, b] * basis[j, a] for i, j in edges]
            for a, b in combinations_with_replacement(range(basis.cols), 2)
        ]
    )
    return x, basis, mix, mix * quad


def exact(names):
    x, _, mix, curvature = system(names)
    left = curvature.inv() * mix
    return x, DIAG * left, OFF * left


def survey(names):
    x, d, e = exact(names)
    return x, np.array(d, dtype=float).ravel() - H * np.array(e, dtype=float).ravel()


def supports(names):
    """Minimize the support of the trace on up to seven points."""
    _, _, mix, m = system(names)
    rank = m.rank()
    target = DIAG.col_join(OFF)
    if m.col_join(target).rank() > rank:
        return rank, None
    if rank == 6:
        _, d, e = exact(names)
        return rank, sum(1 for a, b in zip(d, e, strict=True) if a or b)
    # Only two trace-complete sets are rank five. In the solution family
    # each nonconstant column can force at most one value of the free pair.
    assert rank == 5 and mix.rows == 6
    p, t = m.T.gauss_jordan_solve(target.T)
    score = p.T * mix
    t0, t1 = t[0, 0], t[0, 1]
    options = []
    for a, b in score.T.tolist():
        if a.has(t0):
            opt = (sp.solve(a, t0)[0], sp.solve(b, t1)[0])
            options.append(opt)
    return rank, min(
        sum(1 for a, b in score.subs({t0: v, t1: w}).T.tolist() if a or b)
        for v, w in options
    )


def additions():
    """All 21 original slopes, plus a subset of the seven new Y chords."""
    names = "123456XY"
    _, _, mix, m = system(names)
    edges = list(combinations(names, 2))
    for count in range(8):
        solutions = []
        for keep in combinations(names[:-1], count):
            # Motion constraints are embodied in mix.
            kill = [j for j, (a, b) in enumerate(edges) if b == "Y" and a not in keep]
            constraints = m.row_join(mix[:, kill])
            target = DIAG.col_join(OFF).row_join(sp.zeros(2, len(kill)))
            if constraints.col_join(target).rank() == constraints.rank():
                solutions.append("".join(keep))
        if solutions:
            return solutions
    raise ValueError("no extension")


def census():
    out = {}
    for n in (6, 7):
        hist = {}
        best = 22
        winners = []
        for name in map("".join, combinations(ALL, n)):
            rank, pairs = supports(name)
            key = f"rank {rank}, pairs {pairs}" if pairs else f"rank {rank}, incomplete"
            hist[key] = hist.get(key, 0) + 1
            if pairs is not None and pairs <= best:
                if pairs < best:
                    winners = []
                best = pairs
                winners.append(name)
        out[n] = dict(counts=hist, shortest=winners)
    return out


def panel(name):
    _, basis, mix, m = system(name)
    out = dict(
        dependencies=basis.T.tolist(),
        pair_rows=mix.tolist(),
        curvature=m.tolist(),
        rank=m.rank(),
        det=m.det(),
    )
    if m.det():
        _, d, e = exact(name)
        pairs = map("".join, combinations(name, 2))
        out["weights"] = dict(
            (pair, [str(a), str(b)])
            for pair, a, b in zip(pairs, d, e, strict=True)
            if a or b
        )
        out["gain"] = float(np.abs(survey(name)[1]).sum())
    return out


def report():
    data = dict(
        manifest=json.loads(pv.guide.guide.OUT.read_text())["manifest"],
        names={k: [v, x.tolist()] for k, (v, x) in points().items()},
        layouts=census(),
        extend_X_by_Y=additions(),
        panels={
            n: panel(n)
            for n in ("123456X", "123456Y", "123456Z", "12356XY", "12456WZ", "12345XY")
        },
    )
    return json.loads(json.dumps(data, default=int))


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
