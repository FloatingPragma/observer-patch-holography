"""Read four layer profiles on three field visits, plus a quantitative angular symmetry control."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import comb

import sympy as sy

from .rail_caps import ACTIVE, HERE, decode, digest, encode, qr, read
from .rail_collar import rail_flux, rail_glue
from .rail_layers import N, chart, hankel, inv, powers, transfer


def basis(cap):
    idx = list(ACTIVE)
    lags = [decode(m)[idx, idx] for m in cap["responses"]]
    data = read("rail_layers")
    lags.append(decode(data["eighth_direct"])[idx, idx])
    m = powers(lags)
    G = hankel(m[:-1])
    R, W = chart(G)
    Z = transfer(R, W, hankel(m[1:]))
    return R, W, Z


def recover(y, t, R, W):
    """A centred window of seven surface increments. Degree j costs j subsequent visits."""
    if min(y) > t - 3 or max(y) < t + 3:
        raise ValueError("missing visit within the propagation window")
    blocks = [
        sum(
            (comb(j, k) * y[t + j - 2 * k] for k in range(j + 1)), sy.zeros(*y[t].shape)
        )
        / 2**j
        for j in range(4)
    ]
    return inv(W) * R.T * sy.Matrix.vstack(*blocks)


def angular(Z):
    p = Z[:N, :N].charpoly()
    intervals = sorted(p.intervals(eps=sy.Rational(1, 10**9)))
    assert len(intervals) == 9 and all(k == 1 for _, k in intervals)
    ranges = [pair for pair, _ in intervals]
    lo, hi = zip(*ranges, strict=True)
    # Fit 5,3,1 descending angular degree at the first radial block.
    a = (lo[4] - hi[0]) / 2
    b = (hi[4] - lo[0]) / 2
    x1 = sy.Rational(18, 25)
    for x2 in [(lo[0] + lo[4]) / 2, (hi[0] + hi[4]) / 2]:
        x0 = (3 * x1 - x2) / 2
        assert x2 < x1 < x0 < 1
        for i in range(5, 9):
            centre = x1 if i < 8 else x0
            assert max(abs(centre - lo[i]), abs(centre - hi[i])) < a
    assert sy.Rational(58398, 10**6) < a <= b < sy.Rational(58399, 10**6)
    return {
        "roots": [list(map(str, r)) for r in ranges],
        "minimum_operator_error_interval": [str(a), str(b)],
        "dipole_for_witness": str(x1),
    }


def geometry(cap):
    edges = list(map(tuple, cap["ordered_edges"]))
    g = rail_flux.Chart(rail_glue.inputs()[3])
    for d in edges:
        g.face(*d)
        g.face(*d[::-1])
    face = g.face(1597177748, 1597177751)
    for _ in range(4):
        for i in range(len(g.area)):
            for a, b in g.boundary[i]:
                g.face(b, a)
    n = len(g.area)
    C = sy.zeros(n, 14)
    X = sy.eye(n)
    for i, bd in enumerate(g.boundary):
        for d in bd:
            X[i, i] -= sy.Rational(1, 18 * g.area[i])
            if d[::-1] in g.index:
                j = g.index[d[::-1]]
                X[i, j] += sy.Rational(1, 18 * g.area[j])
            for edge, sgn in ((d, 1), (d[::-1], -1)):
                if edge in edges:
                    C[i, edges.index(edge)] = sgn
    B = C[:, list(ACTIVE)]
    U = sy.SparseMatrix(X)
    V = [B]
    for _ in range(3):
        V.append(U * V[-1])
    weights = sy.diag(*(sy.Rational(1, 9 * w) for w in g.area))
    return g, edges, face, sy.Matrix.hstack(*V), weights


def identified(q, bk, ga):
    """Integer amplitudes on the specified three launch axes only."""
    a = round(-9 * q - 9 * bk / 2)
    b = round(-9 * q + 9 * bk / 2)
    return a, b, round(-162 * ga - 22 * a - 2 * b)


def gains(R, W):
    V = inv(W) * R.T
    filters = []
    for i in range(-3, 4):
        filters.append(
            sum(
                (
                    V[:, j * N : (j + 1) * N] * comb(j, (j - i) // 2) / 2**j
                    for j in range(abs(i), 4, 2)
                ),
                sy.zeros(36, N),
            )
        )
    F = sy.Matrix.hstack(*filters)
    return [
        str(max(sum(map(abs, row)) for row in F[i : i + N, :].tolist()))
        for i in range(0, 36, N)
    ]


def make():
    cap = read("rail_caps")
    R, W, Z = basis(cap)
    g, edges, face, V, H = geometry(cap)
    assert 54 * R.T * V.T * H * V * R == W
    y = {j: [] for j in range(1, 10)}
    direct = {j: [] for j in (4, 5, 6)}
    tags = []
    letters = []
    for name, a, b in [
        ("AC", 0, -4),
        ("BD", 4, 0),
        ("BC", 4, -4),
        ("AD_ambient", 0, 0),
    ]:
        tags.append(name)
        e = defaultdict(F)
        qr.fb.add(e, edges[1], a)
        qr.fb.add(e, edges[3], b)
        if name == "AD_ambient":
            for d in g.boundary[face]:
                qr.fb.add(e, d, 1)
        z = [F()] * len(g.area)
        for j in range(1, 10):
            prev = e
            e, z = qr.fb.step(g, (e, z))
            y[j].append(sy.Matrix([e[edges[i]] - prev[edges[i]] for i in ACTIVE]))
            if j == 1:
                q, bk = [e[edges[i]] - prev[edges[i]] for i in [11, 7]]
            if j == 2:
                ga = e[edges[0]] - prev[edges[0]]
                assert identified(q, bk, ga) == (a, b, int(name == "AD_ambient"))
                letters.append(list(map(str, [q, bk, ga])))
            if j in direct:
                direct[j].append(sy.Matrix(z))
    surface = {j: sy.Matrix.hstack(*ys) for j, ys in y.items()}
    extra = decode(read("rail_power")["AD_exterior_difference"])
    for j in range(1, 10):
        lag = decode(
            cap["responses"][j]
            if j < 8
            else read("rail_layers")["eighth_direct"]
            if j == 8
            else read("rail_ninth")["ninth_direct"]
        )
        assert surface[j][:, :2] == lag[list(ACTIVE), [3, 1]] * sy.diag(4, -4) / 54
        if j < 8:
            assert (
                surface[j][:, 3]
                == (extra[j, list(ACTIVE)] - extra[j - 1, list(ACTIVE)]).T
            )
    values = {}
    for j, columns in direct.items():
        values[j] = recover(surface, j, R, W)
        assert values[j] == inv(W) * R.T * V.T * sy.Matrix.hstack(*columns)
    # The first three layers have no coupling to a fifth layer.
    drive = values[4] + values[6] - 2 * Z * values[5]
    assert drive[: 3 * N, :].is_zero_matrix and not drive[3 * N :, :].is_zero_matrix
    assert all(u[:, 0] + u[:, 1] == u[:, 2] for u in values.values())
    assert all(u[:, 3] != sy.zeros(36, 1) for u in values.values())
    return {
        "scope": "2a. Electric increments relative to AD. Calibrated on ordered pulses, checked on three material contrasts and a word-dependent exterior. No identification with proper radial distance.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_caps.json",
                "rail_layers.json",
                "rail_ninth.json",
                "rail_power.json",
            )
        },
        "contrasts": tags,
        "increments_Q1_BK1_GA2": letters,
        "integer_launch_contrast_error_exclusive": "1/324",
        "layer_row_sums": gains(R, W),
        "faces_for_check": len(g.area),
        "increments": {str(j): encode(u) for j, u in surface.items()},
        "profiles": {str(j): encode(u) for j, u in values.items()},
        "terminal_drive": encode(drive[3 * N :, :]),
        "checked_entries": 3 * 4 * N * 4,
        "angular_control": angular(Z),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
