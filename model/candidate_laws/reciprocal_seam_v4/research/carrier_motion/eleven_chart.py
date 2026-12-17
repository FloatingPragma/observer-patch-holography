"""Two independent field panels. Predict four neighbour placements from seven.

All face arithmetic is rational. The coordinates belong to Q(sqrt(30)).
The placement comparison is static, with prescribed preparation paths.
"""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise

import sympy as s

from . import dial_field
from .registration import HERE, digest

NAMES = "GABCDEFJKLH"
SCALE = [18] * 5 + [162]
# Star gradients on A, B, D, E. Last four rows test extrapolation.
BORDER = s.Matrix(
    [
        [-1, 3, -1, 0, 0, 0, 0],
        [0, -1, 3, -1, 0, 0, 0],
        [0, 0, 0, -1, 3, -1, 0],
        [0, 0, 0, 0, -1, 3, -1],
    ]
)
STARS = (-BORDER).row_join(s.eye(4))
C_STAR = s.Matrix([[0, 0, 1, -2, 1, 0, 0, 0, 0, 0, 0]])
REL = s.Matrix.vstack(STARS[0, :], STARS[1, :] + C_STAR + STARS[2, :], STARS[3, :])
W = s.Matrix([[-10, 9, -10]]) * REL
ONE = s.ones(11, 1)


def inputs():
    paths = [HERE / f"strand_{name}.json" for name in ("chart", "signs", "seven")]
    chart, signs, seven = [json.loads(p.read_bytes()) for p in paths]
    source = {k: chart[k] for k in ("run", "manifest_sha256", "release", "seed")}
    for row in (signs, seven):
        assert all(row[k] == v for k, v in source.items())
        assert row["chart"] == digest(paths[0])
    source["inputs"] = {p.name: digest(p) for p in paths}
    return source, chart, signs, seven


def replay():
    source, chart, signs, seven = inputs()
    case = chart["cases"]["second"]
    g = case["guide"]
    near = {a: r[:3] for a, *r in case["rows"]}
    ports = {a: r[3:] for a, *r in case["rows"]}
    contacts = [(a, b) for a in g for b in near[a] if b > 0 and b not in g]
    homes = [seven["guide"][0], *g, 1597177414]
    tree = list(pairwise(homes)) + [(a, b) for a, b in contacts if b not in homes]
    homes += [b for _, b in tree[6:]]
    assert homes[-1] == seven["guide"][-1] and len(set(homes)) == 11
    assert all(b in near[a] for a, b in tree)
    assert {tuple(sorted(e)) for e in tree} == {
        tuple(sorted((a, b))) for a in g for b in near[a] if b > 0
    }
    assert len([b for b in near[g[2]] if b > 0]) == 2
    cells = dial_field.rings(g, near.__getitem__, chart["depth"])
    areas = [a for _, a, _ in cells]
    edges = sorted({e for _, _, r in cells for e in r})
    index = {e: i for i, e in enumerate(edges)}

    def link(e):
        a, b = e
        return index[tuple(sorted(e))], 1 if a < b else -1

    taps = {}
    for h in "PQ":
        taps[h] = [
            link((a, near[a][ports[a].index(p)])) for a, p in signs["panels"][h]["taps"]
        ]
    wires = list(map(link, tree))
    assert len({i for i, _ in taps["P"] + taps["Q"] + wires}) == 18
    # Sparse face update, including every face reached in either write.
    by_edge = [[] for _ in edges]
    for j, (_, _, row) in enumerate(cells):
        for e, c in row.items():
            by_edge[index[e]].append((j, c))

    def advance(E, phi):
        for i, v in E.items():
            for j, c in by_edge[i]:
                assert cells[j][0] <= 1
                phi[j] = phi.get(j, 0) - v * c / 3
        for j, v in phi.items():
            for e, c in cells[j][2].items():
                i = index[e]
                E[i] = E.get(i, 0) + v * c / (3 * areas[j])

    def read(E, bank):
        return [E.get(i, F()) * sgn for i, sgn in bank]

    start = []
    codes = {h: [] for h in taps}
    field = []
    for i in range(11):
        j = i if i < 7 else homes.index(tree[i - 1][0])
        active = wires[:j] + ([] if i < 7 else [wires[i - 1]])
        E = {e: F(-sign) for e, sign in active}
        start.append(read(E, wires))
        phi = {}
        advance(E, phi)
        field.append(read(E, wires))
        first = {h: read(E, taps[h]) + [field[-1][2 + k]] for k, h in enumerate(taps)}
        advance(E, phi)
        for k, h in enumerate(taps):
            r = first[h] + [read(E, taps[h])[k]]
            scaled = [v * c for v, c in zip(r, SCALE, strict=True)]
            assert all(v.denominator == 1 for v in scaled)
            codes[h].append([int(v) for v in scaled])
    # Each signed sum is the gradient of minus one at its central node.
    G = STARS * s.Matrix(start)
    for k, a in enumerate([g[0], g[1], g[3], g[4]]):
        assert list(G[k, :]) == [int(c == a) - int(b == a) for b, c in tree]
    assert G == STARS * s.Matrix(field)
    for h, rows in codes.items():
        for i, old in zip(
            [0, 1, 2, 3, 4, 5, 10], seven["arms"][h]["pilot"], strict=True
        ):
            assert all(
                abs(2 * (z * seven["den"] - r * c)) <= c
                for z, r, c in zip(rows[i], old, SCALE, strict=True)
            )
    return source, homes, [s.Matrix(v) for v in codes.values()], s.Matrix(field), G


def design(x):
    return s.Matrix(
        [
            [1, *v, *(a * b for a, b in combinations_with_replacement(v, 2))]
            for v in x.tolist()
        ]
    ).applyfunc(s.expand)


def base(codes):
    delta = codes - ONE * codes[1, :]
    axes = delta[[2, 3, 5], 1:4]
    axes[2, :] -= delta[4, 1:4]
    axes[1, :] -= delta[2, 1:4]
    L = delta[:, 1:4] * axes.inv()
    d = delta[:, 0] - L * s.ones(3, 1)
    pilot = delta[[2, 3, 5], 5]
    pilot[2] -= delta[4, 5]
    pilot[1] -= delta[2, 5]
    j = delta[:, 5] - L * pilot
    return L, d, j


def positions(codes, reverse=1):
    L, d, j = base(codes)
    # Calibrate only on G,A,B,C,D,E,F. Use both signed residuals.
    a, b, c = [s.eye(3)[i, :] for i in range(3)]
    t = reverse * s.sqrt(30) / 20
    g = -a / 2 + t * (a - 6 * b + c)
    f = c / 2 + t * (c - a)
    Y = d.row_join(j)
    return (L + Y * Y[[0, 6], :].inv() * s.Matrix.vstack(g + a, f)).applyfunc(s.expand)


def obstruction(X, L, d):
    # Any 3-plane of affine columns of [L d] must be totally isotropic
    # for one nonzero combination S of the three simultaneous relations.
    assert X.rank() == 8 and REL.rank() == 3 and REL * X == s.zeros(3, X.cols)
    u, v, w = s.symbols("u v w")
    T = L.row_join(d)
    assert ONE.row_join(T).rank() == 5
    S = T.T * s.diag(*(s.Matrix([[u, v, w]]) * REL)) * T
    S = S.applyfunc(s.expand)
    C = S.adjugate()
    assert s.expand(C[0, 2] - C[1, 3] - 2 * u * v * w) == 0
    assert s.expand(C[1, 3] - 2 * v * (u * v + 2 * u * w + v * w)) == 0
    assert (
        s.expand(C[3, 3] - 2 * v * (11 * u * v + 12 * u * w + 10 * v * v + 11 * v * w))
        == 0
    )
    assert s.expand(C[1, 1].subs(v, 0) - 6 * u * w * (u + w)) == 0
    r = s.Matrix(s.symbols("x y z t"))
    x, _, z, t = r
    assert (
        s.expand((r.T * S.subs({v: 0, w: -u}) * r)[0] - 2 * u * (x - z) * (x + z - t))
        == 0
    )
    for var, h in ((u, x), (w, z)):
        M = S.subs({q: 0 for q in (u, v, w) if q != var}).subs(var, 1)
        assert s.expand((r.T * M * r)[0] - h * h - t * t - (h - t) ** 2) == 0
    failures = []
    for A in (
        s.Matrix.hstack(L[:, 0] + L[:, 2], L[:, 1], d),
        L + d * s.Matrix([[1, 0, 1]]),
    ):
        Z = design(A)
        assert Z.rank() == 9 and Z.row_join(X).rank() == 10
        n = Z.T.nullspace()[0].T
        n *= s.ilcm(*(a.q for a in n))
        assert n * X != s.zeros(1, X.cols)
        failures.append(
            {"relation": list(map(int, n)), "residual": list(map(int, n * X))}
        )
    return {"moment": [[str(x) for x in r] for r in S.tolist()], "exceptions": failures}


def ints(M):
    return [[int(a) for a in r] for r in M.tolist()]


def make():
    source, homes, (P, Q), field, G = replay()
    X = ONE.row_join(P).row_join(Q)
    L, d, p = base(P)
    R, e, q = base(Q)
    assert R == L and e == d and p == 21 * d + q
    controls = obstruction(X, L, d)
    # The first four, one delayed reading and a constant span the
    # intersection of the two panels. The inner taps can be held back.
    assert ONE.row_join(L).row_join(d).row_join(q).rank() == 6
    forecasts = {}
    for name, A in zip("PQ", (P, Q), strict=True):
        assert ONE[:7, :].row_join(A[:7, :]).det() == 288
        prediction = BORDER * A[:7, :]
        prediction[1 if name == "P" else 2, 4] += -18 if name == "P" else 18
        assert prediction == A[7:, :]
        forecasts[name] = {"first_seven": ints(A[:7, :]), "held_four": ints(prediction)}
    gram = 2 * s.eye(3) + s.ones(3, 3)
    full = []
    for sense in [1, -1]:
        V = positions(P, sense)
        assert V == positions(Q, sense)
        assert (
            s.expand(V[0, :] * gram * V[0, :].T)[0].expand() / 3
            == s.Rational(51, 20) + sense * s.sqrt(30) / 30
        )
        B = design(V)
        assert W * B == s.zeros(1, 10)
        det = s.expand(B[:10, :].det(method="domain-ge"))
        assert det == s.Rational(63, 8)
        assert W * X == s.zeros(1, 13)
        full.append(
            {
                "positions": [[str(a) for a in row] for row in V.tolist()],
                "GA_squared_over_AB_squared": str(
                    s.Rational(51, 20) + sense * s.sqrt(30) / 30
                ),
                "first_ten_determinant": str(det),
            }
        )
    counter = W * field
    assert counter[1] == 19
    # One extra directed reading AB. If only P or only Q gains it,
    # the intersection of the two affine spans still has dimension six.
    AB = field[:, 1]
    assert REL * AB == s.Matrix([-1, 1, 0])
    assert X.row_join(AB).rank() == 9
    stars = STARS.col_join(C_STAR)
    harmonic = ONE.row_join(L).row_join(d).row_join(q)
    assert stars.rank() == 5 and stars * harmonic == s.zeros(5, 6)
    assert harmonic[[0, 1, 2, 3, 5, 6], :].det() != 0
    assert all(ONE.row_join(Y).row_join(AB).rank() == 8 for Y in (P, Q))
    # For every harmonic chart a star of squares is a sum over incident
    # squared differences. The first four stars include AB, BC, DE.
    assert L[2, :] - L[1, :] == s.eye(3)[0, :]
    assert L[3, :] - L[2, :] == s.eye(3)[1, :]
    assert L[5, :] - L[4, :] == s.eye(3)[2, :]
    # With GA and AB the sole row relation is the E star. A point
    # equal to a convex average also on every square has no spread.
    extended = X.row_join(field[:, :2])
    assert extended.rank() == 10 and REL[2, :] * extended == s.zeros(1, 15)
    assert P[4, :] != P[5, :] and Q[4, :] != Q[5, :]
    assert design(P[:, :4]).rank() == design(Q[:, :4]).rank() == 11
    assert sum(map(abs, W)) == 192
    return {
        "source": source,
        "names": dict(zip(NAMES, homes, strict=True)),
        "scope": "2a to 2b. Static unit differences, two free writes. Placed sources and calibrated gains. Distinct oblique extensions. Clocks and proper ranges open.",
        "scales": SCALE,
        "forecasts": forecasts,
        "tree_gradients": ints(G),
        "relations": ints(REL),
        "four_tap_exclusion": controls,
        "quadratic_relation": list(map(int, W)),
        "charts": full,
        "first_write_unscaled_tree_residual": list(map(int, counter)),
        "AB_at_first_write": [str(z) for z in AB],
        "AB_star_values": list(map(int, REL * AB)),
        "GA_AB_star_values": ints(REL * field[:, :2]),
        "four_coordinate_design_ranks": [11, 11],
        "AB_fixed_chart_minimax_error": "19/192",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
