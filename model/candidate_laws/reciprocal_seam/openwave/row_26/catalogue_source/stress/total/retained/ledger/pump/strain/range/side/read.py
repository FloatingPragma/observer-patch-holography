"""Infer the clamped frequency shift from one exterior turn."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, diag, ones, zeros, symbols, factor

from .. import read as base

HERE = Path(__file__).resolve().parent
EVEN = Matrix([[6, -1], [-2, 6]])
AVG = Matrix([[Q(1, 2), 0, Q(1, 2)], [0, 1, 0]])
W = diag(2, 1)
FACES = base.FACES
t = symbols("t")


def invisible(t):
    # Q is orthogonal for the two end copies and one middle copy.
    q = Matrix([[1 - 2 * t * t, -2 * t], [4 * t, 1 - 2 * t * t]]) / (1 + 2 * t * t)
    assert (q.T * W * q - W).applyfunc(factor) == zeros(2)
    x = diag(*(q * ones(2, 1)))
    # The entire even evolution is conjugate with constant input and
    # exterior return preserved.
    change = x.inv() * q
    z = (change * EVEN * change.inv()).applyfunc(factor)
    weights = x * x
    springs = (weights * z).applyfunc(factor)
    a = -springs[0, 1]
    b = factor(springs[0, 0] - a)
    c = factor(springs[1, 1] - 2 * a)
    assert factor(springs[1, 0] + 2 * a) == 0
    assert factor(2 * b + c - 14) == 0
    assert factor(2 * weights[0, 0] + weights[1, 1] - 3) == 0
    assert (change * ones(2, 1) - ones(2, 1)).applyfunc(factor) == zeros(2, 1)
    assert (Matrix([[2 * b, c]]) * change - Matrix([[10, 4]])).applyfunc(
        factor
    ) == zeros(1, 2)
    return (a, b / 5, c / 4, weights[0, 0], weights[1, 1]), z


def gains(C, A, parameters):
    a, b, c, u, v = parameters
    g = ones(C.rows, 1)
    magnetic = A.inv().diagonal().T
    for j, mass in zip(FACES, (u, v, u), strict=True):
        magnetic[j] = 1 / Q(mass)
    counts = [0, 0, 0]
    for k in range(C.rows):
        if C[k, 0] or C[k, 1] or C[k, 3]:
            i = 0 if not C[k, 2] else 2 if C[k, 3] else 1
            counts[i] += 1
            g[k] = parameters[i]
    assert counts == [2, 10, 4]
    return g, magnetic


def recover(y, b):
    slopes = Matrix.hstack(9 * y[1], 9 * (2 * y[1] - y[2]))
    inputs = Matrix.hstack(ones(2, 1) * b[0], y[1] - ones(2, 1) * b[1])
    return slopes * inputs.inv()


def absolute(z, k):
    # Reciprocity fixes the ratio of the magnetic weights.
    ratio = 2 * z[0, 1] / z[1, 0]
    rows = z * ones(2, 1)
    u = k / (2 * rows[0] + ratio * rows[1])
    v = u * ratio
    return (-u * z[0, 1], u * rows[0] / 5, v * rows[1] / 4, u, v)


def launch(C, g, magnetic):
    e = C[:, 8]
    b = zeros(C.cols, 1)
    y = []
    side = []
    for n in range(3):
        b -= magnetic.multiply_elementwise(C.T * g.multiply_elementwise(e)) / 3
        y.append(AVG * b[FACES, :])
        if n < 2:
            side.append(b[2])
        e += C * b / 3
        if n == 0:
            e1 = e.copy()
    assert y[0] == zeros(2, 1) and side[0] == Q(4, 57)
    # The exterior residual prices all fourteen inner contacts with
    # one measurement of the magnetic step and known outside gains.
    exterior = 0
    payment = 0
    interior = 0
    for k in range(C.rows):
        if C[k, 2]:
            if C[k, 0] or C[k, 3] or C[k, 1]:
                interior += 1
                payment += g[k] * C[k, 2] * e1[k] * side[0] / 108
            else:
                assert g[k] == 1
                exterior += C[k, 2] * e1[k]
    assert interior == 14
    total = (-57 * (side[1] - side[0]) - exterior) * 3 / side[0]
    assert payment == total * side[0] ** 2 / 324
    return recover(y, side), y, side, exterior, total, payment


def pressure(C, g, magnetic):
    # Independent pressure ticket, never part of the sounding.
    e = zeros(C.rows, 1)
    b = zeros(C.cols, 1)
    b[0], b[1] = -114, 114
    x = []
    for _ in range(2):
        b -= C.T * g.multiply_elementwise(e) / 3
        e += C * magnetic.multiply_elementwise(b) / 3
        x.append((C[:, 0] - C[:, 1]).dot(e) / 12)
    return x[1] / x[0]


def run(full=False):
    src, p, C, _, _ = base.hand.charts(full)
    _, _, A = base.pump.chart()
    assert src["circuits"][4]["face"] == 77347 and not src["circuits"][4]["inside"]
    assert p["ids"][8] == 77347 and C[:, 8].dot(C[:, 2]) == -4
    assert all(
        min(i, j) >= 0
        for i, j in zip(p["left"], p["right"], strict=True)
        if i in (*FACES, 2, 8) or j in (*FACES, 2, 8)
    )
    family, z = invisible(t)
    assert factor(z[0, 0].diff(t).subs(t, 0)) == 8
    data = {}
    for w in (Q(0), Q(1, 64), -Q(1, 64)):
        params = [x.subs(t, w) for x in family]
        assert min(params) > Q(4, 5) and max(params) < Q(6, 5)
        g, h = gains(C, A, params)
        matrix, y, b, outer, total, payment = launch(C, g, h)
        assert list(absolute(matrix, total)) == params
        assert matrix == z.subs(t, w)
        held = pressure(C, g, h)
        assert held == 2 - matrix[0, 0] / 9
        if w == 0:
            shared = b
        assert b == shared
        data[str(w)] = dict(
            gains=list(map(str, params)),
            exterior=str(outer),
            k=str(total),
            payment=str(payment),
            interior=base.encode(Matrix.hstack(*y)),
            shared=list(map(str, b)),
            recovered=base.encode(matrix),
            held_ratio=str(held),
        )
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        probes=data,
        slope=str(-z[0, 0].diff(t).subs(t, 0) / 9),
        work_per_parameter=str(-z[0, 0].diff(t).subs(t, 0) * Q(361, 5)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the external probe and two matched controls.")
    else:
        print(json.dumps(result, indent=2))
