"""Exact minimax test for identifying the count radius with a Euclidean ruler."""

from hashlib import sha256
from itertools import combinations
import json

import sympy as sp

from ...holography.receivers import glue

PAIRS = tuple(combinations(range(7), 2))
SHORT = ((1, 3), (1, 5), (2, 6), (3, 6))
LONG = ((0, 1), (3, 5), (4, 6))


def anchors():
    path = glue.HERE / "glue.json"
    raw = path.read_bytes()
    receipt = json.loads(raw)
    if (receipt["manifest_sha256"] != glue.PIN or
            receipt["joined_sha256"] != glue.HASH or
            receipt["panel"] != list(glue.PANEL) or
            receipt["anchors"] != glue.ORIGINS.tolist()):
        raise ArithmeticError("Unbound receiver coordinates")
    sets = []
    for key in ("anchors", "other_anchors"):
        table = sp.Matrix(receipt[key])
        x = table[:, 1:]-table[:, 0]*sp.ones(1, 3)
        if key == "anchors" and x.tolist() != receipt["relative_contrasts"]:
            raise ArithmeticError("Changed contrast map")
        sets.append(x)
    return sha256(raw).hexdigest(), sets


def data(x):
    scale, rows = {}, {}
    for pair in PAIRS:
        i, j = pair
        a, b, c = x[i, :]-x[j, :]
        diameter = max(0, a, b, c)-min(0, a, b, c)
        scale[pair] = sp.Rational(diameter, 2)
        rows[pair] = sp.Matrix([[a*a, a*b, a*c, b*b, b*c, c*c]])/scale[pair]**2
    for i, j in combinations(range(4), 2):
        if scale[i, j] != (1 if i == 0 else 2):
            raise ArithmeticError("Changed near anchors")
    return rows


def distortion(x):
    """Primal and dual witnesses. The solver is rational and uses no search tolerance."""
    rows = data(x)
    lo = sp.Matrix.vstack(*(rows[k] for k in SHORT))
    hi = sp.Matrix.vstack(*(rows[k] for k in LONG))
    active = lo.row_join(sp.zeros(4, 1)).col_join(hi.row_join(-sp.ones(3, 1)))
    solution = active.inv()*sp.Matrix([1]*4+[0]*3)
    a, b, c, d, e, f, ratio = solution
    metric = sp.Matrix([[a, b/2, c/2], [b/2, d, e/2], [c/2, e/2, f]])
    if any(metric[:n, :n].det() <= 0 for n in range(1, 4)):
        raise ArithmeticError("Ruler has lost rank")
    if any(not 1 <= (m*solution[:6, :])[0] <= ratio for m in rows.values()):
        raise ArithmeticError("Missed bound")
    weights = active.T.inv()*sp.Matrix([0]*6+[1])
    u, v = weights[:4, :], -weights[4:, :]
    if (min(list(u)+list(v)) <= 0 or sum(v) != 1 or sum(u) != ratio
            or u.T*lo != v.T*hi):
        raise ArithmeticError("No matching lower bound")
    return ratio, metric, list(u), list(v)


def flat(x):
    """The limit for the other placement. Apply arbitrarily small positive regularization."""
    rows = data(x)
    g = sp.eye(3)/2-sp.ones(3)/6
    coefficients = sp.Matrix([2, -2, -2, 2, -2, 2])/6
    values = [(m*coefficients)[0] for m in rows.values()]
    if min(values) != 1 or max(values) != sp.Rational(4, 3) or g.rank() != 2:
        raise ArithmeticError("Flat limit failed")
    return g


LOCAL = tuple(combinations(range(4), 2))
INPUTS = LOCAL+((0, 4), (2, 4))


def forecast(squares, error=0):
    """Use only eight calibrated squared ranges. Withhold the other thirteen."""
    if set(squares) != set(INPUTS) or error < 0:
        raise ValueError("Check range inputs")
    d = {pair: sp.Rational(value) for pair, value in squares.items()}
    if min(d.values()) <= 0 or d[0, 2] <= error:
        raise ValueError("Unresolved range")
    gram = sp.zeros(3)
    for i in range(1, 4):
        gram[i-1, i-1] = d[0, i]
        for j in range(i+1, 4):
            dot = (d[0, i]+d[0, j]-d[i, j])/2
            gram[i-1, j-1] = gram[j-1, i-1] = dot
    if not gram.is_positive_definite:
        raise ValueError("Measured central Gram matrix lacks three positive directions")
    width = (d[0, 4]+d[0, 2]-d[2, 4]-3*gram[0, 1]-4*gram[1, 2])/d[0, 2]
    radius = (sp.Rational(23, 2)+abs(width))*error/(d[0, 2]-error)
    if width+radius < 4 or width-radius > 1674:
        raise ValueError("Outside the published interpolation")
    _, (base, other) = anchors()
    coordinates = -(base+(width-4)*(other-base)/1670)/2
    predicted = {}
    for i, j in PAIRS:
        offset = coordinates[i, :]-coordinates[j, :]
        predicted[i, j] = (offset*gram*offset.T)[0]
    if error == 0 and any(predicted[pair] != d[pair] for pair in INPUTS):
        raise ValueError("Range sum inconsistent with the inferred width")
    return width, radius, {pair: predicted[pair] for pair in PAIRS if pair not in INPUTS}


if __name__ == "__main__":
    pin, (base, other) = anchors()
    print(pin, distortion(base), flat(other), sep="\n")
