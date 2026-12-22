"""Independent golden-coordinate interval certificate for the two source tangents."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

from mpmath import iv

HERE = Path(__file__).resolve().parent
iv.dps = 55
G = (1 + iv.sqrt(5)) / 2
P = list(
    map(
        iv.matrix,
        [
            (0, 1, G),
            (1, G, 0),
            (-1, -G, 0),
            (0, -1, -G),
            (1, -G, 0),
            (G, 0, 1),
            (-G, 0, -1),
            (-1, G, 0),
            (0, 1, -G),
            (G, 0, -1),
            (-G, 0, 1),
            (0, -1, G),
        ],
    )
)
NODES = (0, 5, 7, 1)
SCHEDULE = ((0, 5), (0, 7), (1, 5), (1, 7))


# The registered seams are the ordinary length-two side edges of the icosahedron.
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return iv.matrix(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def norm(v):
    return iv.sqrt(dot(v, v))


ED = [
    e
    for e in combinations(range(12), 2)
    if abs(float(norm(P[e[1]] - P[e[0]]).mid) - 2) < 0.01
]
INS = [e for e in ED if set(e) <= set(NODES)]
FACES = [
    f for f in combinations(range(12), 3) if all(e in ED for e in combinations(f, 2))
]
ABC = list(product(range(3), repeat=3))
COLS = (0, 1, 2, 5, 7, 9, 10)


def enc(x, places=12):
    from decimal import Decimal, ROUND_FLOOR

    step = Decimal(10) ** (-places)
    mid = int(
        (Decimal(str(float(x.mid))) / step).to_integral_value(rounding=ROUND_FLOOR)
    )
    lo = step * (mid - 1)
    hi = step * (mid + 2)
    assert iv.mpf(str(lo)).b <= x.a and x.b <= iv.mpf(str(hi)).a
    return [str(lo), str(hi)]


def active(e):
    u, v = [P[k] for k in e]
    w = -iv.pi * (iv.sqrt(2) * (u + v) + cross(u, v)) / 20
    x, y, z = w
    n = norm(w)
    h = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return iv.eye(3) + h * (iv.sin(n) / n) + h * h * ((1 - iv.cos(n)) / n**2)


def shot(a, b):
    return (1 - dot(a, b) ** 2) / 2


def conditional_entropy(orders):
    scores = [iv.mpf(0) for _ in ABC]
    for row in orders:
        z = sum(row)
        assert z.a > iv.mpf(".00001") and z.b < 28
        for i, w in enumerate(row):
            if w.b < iv.mpf("1e-44"):
                # Physical likelihood is nonnegative and -u log(u/28) increases
                # throughout this tiny interval, including its continuous value at zero.
                scores[i] += iv.mpf([0, "1e-40"])
            else:
                assert w.a > 0
                scores[i] -= w * iv.log(w / z)
    return scores


def raw():
    law = []
    readings = {e: [iv.mpf(0) for _ in ABC] for e in INS}
    nextword = [iv.mpf(0) for _ in ABC]
    turns = {e: active(e) for e in set(SCHEDULE) | {(1, 5)}}
    for w in range(16):
        fr = {v: iv.eye(3) for v in NODES}
        kernels = []
        for j, (u, v) in enumerate(SCHEDULE):
            gram = fr[u].T * fr[v]
            neg = (w >> j) & 1
            kernels.append(
                [
                    [(1 + (1 - 2 * neg) * gram[a, b] ** 2) / 2 for b in range(3)]
                    for a in range(3)
                ]
            )
            if neg:
                fr[u], fr[v] = turns[u, v] * fr[u], turns[u, v] * fr[v]
        after = {e: fr[e[0]].T * fr[e[1]] for e in INS}
        after_two = (turns[1, 5] * fr[1]).T * fr[7]
        row = []
        for i, (a, b, c) in enumerate(ABC):
            z = iv.mpf(0)
            for d in range(3):
                labels = dict(zip(NODES, (a, b, c, d)))
                weight = (
                    kernels[0][a][b]
                    * kernels[1][a][c]
                    * kernels[2][d][b]
                    * kernels[3][d][c]
                    / 3
                )
                z += weight
                for e in INS:
                    pr = (1 - after[e][labels[e[0]], labels[e[1]]] ** 2) / 2
                    readings[e][i] += weight * pr
                nextword[i] += (
                    weight
                    * (1 - after[1, 5][d, b] ** 2)
                    * (1 - after_two[d, c] ** 2)
                    / 4
                )
            row.append(z)
        law.append(row)
    early = [
        [sum(law[w][i] for w in range(k, 16, 4)) for i in range(27)] for k in range(4)
    ]
    return readings, conditional_entropy(early), conditional_entropy(law), nextword


def derivatives(p, dp, selected):
    volume = iv.mpf(0)
    surface = iv.mpf(0)
    dv = iv.mpf(0)
    da = iv.mpf(0)

    def area(u, v, du, dv):
        n = cross(u, v)
        return norm(n) / 2, dot(n, cross(du, v) + cross(u, dv)) / (2 * norm(n))

    for f in FACES:
        a, b, c = [p[v] for v in f]
        x, y, z = [dp[v] for v in f]
        fraction = iv.mpf(len(set(f) & selected)) / 3
        normal, delta = area(b - a, c - a, y - x, z - x)
        surface += fraction * normal
        da += fraction * delta
        det = dot(a, cross(b, c))
        ddet = dot(x, cross(b, c)) + dot(a, cross(y, c) + cross(b, z))
        volume += fraction * abs(det) / 6
        dv += fraction * (1 if det.a > 0 else -1) * ddet / 6
        for u, v in combinations(f, 2):
            if (u in selected) != (v in selected):
                side, ds = area(
                    (p[u] + p[v]) / 2,
                    (a + b + c) / 3,
                    (dp[u] + dp[v]) / 2,
                    (x + y + z) / 3,
                )
                surface += side
                da += ds
    return [volume, surface, dv, da, da - 2 * surface * dv / (3 * volume)]


def shapes(ref, dq):
    m = iv.matrix(36)
    d = iv.matrix(36, 1)
    axes = [iv.eye(3)[:, k] for k in range(3)]
    for i, (a, b) in enumerate(ED):
        for k in range(3):
            m[i, 3 * a + k] = (P[a][k] - P[b][k]) / 2
            m[i, 3 * b + k] = -m[i, 3 * a + k]
        if (a, b) in dq:
            d[i] = 2 * dq[a, b] / ref[a, b]
    for a, p in enumerate(P):
        for k in range(3):
            m[30 + k, 3 * a + k] = 1
            v = cross(axes[k], p)
            for j in range(3):
                m[33 + k, 3 * a + j] = v[j]
    solved = iv.lu_solve(m, d)
    vel = [iv.matrix([solved[3 * i + j] for j in range(3)]) for i in range(12)]
    return [list(map(enc, derivatives(P, vel, s))) for s in ({0, 5, 7}, set(range(12)))]


def gluing(ref, dq):
    gain = {e: 1 + (dq[e] / ref[e] / 32 if e in dq else 0) for e in ED}
    fs = [f for f in FACES if 0 in f]
    route = [fs[0]]
    for _ in range(4):
        route.append(
            next(f for f in fs if f not in route and len(set(f) & set(route[-1])) == 2)
        )
    result = []
    for conjugate in (False, True):

        def sub(z):
            if abs(float(abs(z).mid) - float(G.mid)) < 0.01:
                return (1 - G) * (1 if z.a > 0 else -1)
            return z

        pts = [iv.matrix([sub(z) for z in p]) for p in P] if conjugate else P
        edge = {e: gain[e] * (pts[e[0]] + pts[e[1]]) for e in ED}

        def length(f, e):
            w = next(i for i in f if i not in e)
            return norm(edge[tuple(sorted((e[0], w)))] - edge[tuple(sorted((e[1], w)))])

        loop = iv.mpf(0)
        for f, g in zip(route, route[1:] + route[:1]):
            e = tuple(sorted(set(f) & set(g)))
            loop += iv.log(length(f, e) / length(g, e))
        result.append(enc(loop))
    return result


def run():
    p, pre, entropy, joint = raw()
    basis = []
    for a, b, c in product(range(3), range(2), range(2)):
        q = [0] * 27
        for k, j, s in ((b, c, 1), (2, 2, 1), (b, 2, -1), (2, c, -1)):
            q[9 * a + 3 * k + j] = s
        basis.append(q)
    z = iv.matrix(
        [[dot(row, basis[i]) for i in COLS] for row in [*p.values(), pre, entropy]]
    )
    det = iv.det(z)
    cof = [
        (-1) ** i
        * iv.det(iv.matrix([[z[r, c] for c in range(7) if c != i] for r in range(6)]))
        for i in range(7)
    ]
    q = [sum(c * basis[k][j] for k, c in zip(COLS, cof)) for j in range(27)]
    sign = 1 if dot(q, entropy).a > 0 else -1
    l1 = sum(abs(v) for v in q)
    q = [sign * x / l1 for x in q]
    for row in [*p.values(), pre]:
        val = dot(row, q)
        assert val.a <= 0 <= val.b and abs(val).b < iv.mpf("1e-34")
    base = {e: sum(v) / 27 for e, v in p.items()}
    orig = [iv.mpf(0)] * 27
    for i, s in ((18, -1), (19, 1), (21, 1), (22, -1)):
        orig[i] = iv.mpf(s) / 2
    do = {e: dot(v, orig) for e, v in p.items()}
    area = shapes(base, do)
    price = dot(entropy, orig) / (-iv.mpf(area[0][-1]))
    return dict(
        precision=iv.dps,
        columns=COLS,
        raw_full_determinant=enc(det, 17),
        blind_entropy_slope=enc(dot(entropy, q)),
        blind_two_contact_slope=enc(dot(joint, q)),
        original_entropy_slope=enc(dot(entropy, orig)),
        inner_rates={str(e): enc(v) for e, v in do.items()},
        regional_and_full_V_A_dV_dA_dAfixed=area,
        designated_inferred_price=enc(price, 8),
        fixed_direction_face_scale_loop=gluing(base, do),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    result = json.loads(json.dumps(run()))
    file = HERE / "intervals.json"
    if parser.parse_args().write:
        file.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(file.read_text())
    print(
        "Certified the cofactor witness, moving intrinsic area and face-unit obstruction with interval arithmetic."
    )
