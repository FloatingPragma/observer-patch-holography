"""Full Fisher tensor and directional derivatives directly from the channel probabilities."""

from fractions import Fraction as F
from itertools import product
from math import log
from ..entropy.check import times, scaled, plus

DIMS = range(3)
INDICES = tuple(product(DIMS, repeat=3))


def inverse(x):
    a, b = x
    return scaled(F(1, a * a - 5 * b * b), (a, -b))


def rational(z):
    assert not z[1]
    return z[0]


def invert(g):
    rows = [[g[i, j] for j in DIMS] + [F(i == j) for j in DIMS] for i in DIMS]
    for i in DIMS:
        assert rows[i][i] > 0
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in DIMS:
            if i != j:
                rows[j] = [
                    a - rows[j][i] * b for a, b in zip(rows[j], rows[i], strict=True)
                ]
    return {(i, j): rows[i][j + 3] for i, j in product(DIMS, repeat=2)}


def derivatives(point, direction, h):
    """Exact changes through second order of the metric and the symmetric cubic tensor."""
    g = {key: (0, 0) for key in product(DIMS, repeat=2)}
    T = {key: (0, 0) for key in INDICES}
    dT = T.copy()
    ddT = T.copy()
    law = (((1, 0), h), ((0, F(1, 5)), 1 - h))
    for (i, p), (j, q), u, v in product(law, law, (1, -1), (1, -1)):
        if p * q == 0:
            continue
        w = (scaled(u, i), scaled(v, j), scaled(u * v, times(i, j)))
        n = plus((1, 0), *(scaled(c, a) for c, a in zip(point, w, strict=True)))
        dn = plus(*(scaled(c, a) for c, a in zip(direction, w, strict=True)))
        rec = inverse(n)
        ratio = scaled(-2, times(rec, dn))
        second = scaled(F(3, 2), times(ratio, ratio))
        for a, b in g:
            dyad = scaled(p * q / 4, times(rec, times(w[a], w[b])))
            g[a, b] = plus(g[a, b], dyad)
            for c in DIMS:
                triple = scaled(-1, times(dyad, times(rec, w[c])))
                T[a, b, c] = plus(T[a, b, c], triple)
                dT[a, b, c] = plus(dT[a, b, c], times(ratio, triple))
                ddT[a, b, c] = plus(ddT[a, b, c], times(second, triple))
    return tuple(
        {k: rational(v) for k, v in tensor.items()} for tensor in (g, T, dT, ddT)
    )


def full(point, direction, h=F(1, 6)):
    """With inv = g inverse, R = (squared norm of T − squared norm of its trace)/4."""
    g, T, dT, _ = derivatives(point, direction, h)
    inv = invert(g)
    dg = {(a, b): sum(T[a, b, c] * direction[c] for c in DIMS) for a, b in g}
    dinv = {(a, b): -sum(inv[a, i] * dg[i, j] * inv[j, b] for i, j in g) for a, b in g}
    r = dr = F(0)
    for (a, b, c), (i, j, k) in product(INDICES, repeat=2):
        s, t, w = (a, i), (b, j), (c, k)
        height = inv[s] * inv[t] * inv[w]
        dh = (
            dinv[s] * inv[t] * inv[w]
            + inv[s] * dinv[t] * inv[w]
            + inv[s] * inv[t] * dinv[w]
        )
        norm = T[a, b, c] * T[i, j, k] - T[a, i, c] * T[b, j, k]
        change = (
            dT[a, b, c] * T[i, j, k]
            + T[a, b, c] * dT[i, j, k]
            - dT[a, i, c] * T[b, j, k]
            - T[a, i, c] * dT[b, j, k]
        )
        r += height * norm
        dr += dh * norm + height * change
    return r / 4, dr / 4


def transfer_test():
    # Coordinates of the 11,12,21,22 mixture (3,1,1,2)/7.
    point = (F(1, 7), F(1, 7), F(3, 7))
    base, a = full(point, (0, -2, -2))  # 11 to 12
    other, b = full(point, (2, 0, -2))  # 22 to 12
    assert base == other and 0 < a < b
    # Exact cancellation of the area coefficient on a realizable two-sided transfer.
    v = (-b / (a + b), (b - a) / (a + b), F(0), a / (a + b))
    assert sum(v) == 0
    assert all(
        w > abs(u) / 4
        for u, w in zip(v, (F(3, 7), F(1, 7), F(1, 7), F(2, 7)), strict=True)
    )
    dxyz = tuple(
        sum(si * t for si, t in zip(column, v, strict=True))
        for column in ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
    )
    assert full(point, dxyz) == (base, 0)
    return dict(
        transfer=[str(t) for t in v],
        scalar=float(base),
        d11_to_12=str(a),
        d22_to_12=str(b),
        ratio=float(a / b),
        target=log(3) / log(2),
        residual_after_binary_calibration=log(3) - float(a / b) * log(2),
        minimum_common_error=(float(b) * log(3) - float(a) * log(2)) / float(a + b),
    )


def quadratic(point, direction, h=F(1, 6)):
    """Independently contract the raised cubic through second order along a line."""
    g, t, dt, ddt = derivatives(point, direction, h)
    pairs = tuple(g)

    def dot(a, b):
        return {(i, j): sum(a[i, k] * b[k, j] for k in DIMS) for i, j in pairs}

    def grad(c):
        return {(i, j): sum(c[i, j, k] * direction[k] for k in DIMS) for i, j in pairs}

    # Series coefficients include the factorial denominators.
    a = invert(g)
    left = dot(a, grad(t))
    b = {k: -x for k, x in dot(left, a).items()}
    x, y = dot(left, b), dot(a, dot(grad(dt), a))
    c = {k: -x[k] - y[k] / 2 for k in pairs}
    ig = (a, b, c)
    cubic = (t, dt, {k: x / 2 for k, x in ddt.items()})
    raised = [
        {
            (i, j, k): sum(
                ig[r][i, m] * cubic[n - r][m, j, k] for r in range(n + 1) for m in DIMS
            )
            for i, j, k in INDICES
        }
        for n in DIMS
    ]

    def coefficient(n):
        answer = 0
        for r in range(n + 1):
            for s in range(n - r + 1):
                d, e = raised[s], raised[n - r - s]
                answer += sum(
                    ig[r][j, k] * (d[i, j, m] * e[m, k, i] - d[i, i, m] * e[m, j, k])
                    for i, j, k, m in product(DIMS, repeat=4)
                )
        return answer / 4

    return coefficient(0), coefficient(1), 2 * coefficient(2)
