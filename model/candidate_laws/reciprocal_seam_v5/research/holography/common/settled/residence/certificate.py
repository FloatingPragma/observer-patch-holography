"""Exact matrix enclosures on all twenty words, with a certified infinite tail."""

import json
from hashlib import sha256
from itertools import permutations

from flint import acb, acb_mat, arb, arb_mat, ctx

from ..relay.check import stream
from .occupation import HERE

A, B, C, D, E = range(5)
ORDER = tuple(permutations(range(5), 2))
I = [i for i, (j, _) in enumerate(ORDER) if j in (B, D)]
ALL = list(range(20))
COLUMNS = list(range(8))
HOMES = (1600534730, 1600534777, 1600534731, 1600534782, 1600534733)
ARCHIVE = "2a7033d23414c6e20a49725a88e9a030f0a3c5ca0f375ea455b78160bf5fef8c"


def check_natural():
    # E-A strict orientation supplies 5,4. The other orientation is a control.
    src = HERE.parents[4] / "openwave/world/fork_archive.json"
    data = json.loads(src.read_bytes())
    assert (
        sha256(src.read_bytes()).hexdigest() == ARCHIVE
        and data["manifest"] == stream.PIN
    )
    root = data["base"]
    rows = {r[0] + root: r for r in data["rows"]}

    def appointments(i):
        r = rows[HOMES[i]]
        readings = bytes.fromhex(r[3])
        path = []
        for s in range(3):
            t = int.from_bytes(readings[8 + 2 * s : 10 + 2 * s], "little")
            q = readings[4 + s]
            if t:
                path.append((t, root + r[2][s], q & 3, (q >> 2) & 3, r[5][s]))
        return sorted(path)

    for i, j, t, l, r in (
        (E, A, 15, 2, 0),
        (A, B, 27, 1, 0),
        (B, D, 28, 1, 0),
        (A, C, 31, 0, 0),
    ):
        assert (t, HOMES[j], l, r, 0) in appointments(i)
        assert (t, HOMES[i], r, l, 0) in appointments(j)
    assert appointments(E)[-1][0] == 15
    assert [appointments(i)[-1][0] for i in (A, B, C, D)] == [31, 28, 31, 28]
    assert [bytes.fromhex(rows[k][3])[1] for k in HOMES] == [0, 0, 0, 1, 1]
    return {"manifest": stream.PIN, "ABCD_E": list(HOMES), "source_receipt": ARCHIVE}


def sub(M, rows, cols):
    return acb_mat([[M[i, j] for j in cols] for i in rows])


def layer(q, edges):
    # In every word the pilot is the sole nonzero charge. Its position fixes
    # the link basis on the tree (zero when still at E). The second index is 4.
    G = acb_mat(20, 20)
    depth = (1, 2, 2, 3, 0)
    for i, (p, h) in enumerate(ORDER):
        G[i, i] = arb(depth[p] * q * q) / 108
        for u, v in edges:

            def swap(j, u=u, v=v):
                return v if j == u else u if j == v else j

            j = ORDER.index((swap(p), swap(h)))
            if i != j:
                G[i, i] += arb.pi() / 4
                G[j, i] -= arb.pi() / 4
    return (G * acb(0, -1)).exp()


def adj(M):
    return M.transpose().conjugate()


def counts(w):
    Z = adj(w) * w
    return [Z[i, i].real + Z[i + 4, i + 4].real for i in range(4)]


def construct(q):
    f = layer(q, ((E, A),))
    g = layer(q, ((A, B),))
    h = layer(q, ((A, C), (B, D)))
    t = acb_mat(
        [
            [
                f[i, ORDER.index((E, j % 4))] if (j >= 4) == (p == E) else 0
                for j in COLUMNS
            ]
            for i, (p, _) in enumerate(ORDER)
        ]
    )
    incoming = f * h * g * t
    K = sub(g * f * h, I, I)
    return K, g, incoming


def read(w):
    return sub(w, I, COLUMNS)


def total(K):
    # After 512 detections the norm of the compressed power bounds all
    # surviving blocks by a geometric tail, including coherent survivors.
    gram = acb_mat([[int(i == j) for j in COLUMNS] for i in COLUMNS])
    U = K
    n = 1
    for _ in range(9):
        gram = gram + adj(U) * gram * U
        U = U * U
        n *= 2
    e = sum(abs(z) ** 2 for z in U.entries())
    assert e < arb("1e-42")
    tail = n * e / (1 - e)
    assert tail < arb("1e-38")
    return gram, arb(0, "1e-38")


def scalar(x):
    assert x.is_finite() and x.rad() < arb("1e-18")
    return round(float(x), 13)


def run(q):
    K, g, inc = construct(q)
    M, tail = total(K)
    q0 = acb_mat([[inc[i, j] if i not in I else 0 for j in COLUMNS] for i in ALL])
    report = {}
    for key, seed in (("after", inc), ("entry", q0), ("present", inc - q0)):
        w = read(g * seed)
        J = counts(w)
        b = adj(w) * M * w
        V = [b[i, i].real + b[i + 4, i + 4].real + tail for i in range(4)]
        H = counts(K * w)
        L = counts(K * K * w)
        if key == "entry":
            assert all(abs(j - J[0]) < arb("1e-50") for j in J)
            assert V[1] + V[3] > V[0] + V[2]
            if q == -3:
                assert min(V[1], V[3]) > max(V[0], V[2])
            else:
                assert V[2] < V[1] < V[0] < V[3]
        if key == "after":
            assert min(J[0], J[2]) > max(J[1], J[3])
            assert min(V[0], V[2]) > max(V[1], V[3])
            # A variation fixing normalization, first positive fraction and
            # complete residence per trial but raising inside load by 1.
            A4 = arb_mat([[1] * 4, J, V, [0, 1, 0, 1]])
            direction = A4.solve(arb_mat([[0], [0], [0], [1]]))
            assert abs(A4.det()) > arb("0.0004")
            assert max(abs(z) for z in direction.entries()) < 4

            def slope(row, direction=direction):
                return (arb_mat([row]) * direction)[0, 0]

            B4 = arb_mat([[1] * 4, J, H, L])
            assert abs(B4.det()) > arb("1e-7")
            decoder = B4.transpose().solve(arb_mat([[0], [1], [0], [1]]))
            assert abs(slope(H)) > arb(".0002") and slope(L) > arb(".003")
            report["equal_mean"] = {
                "determinant": scalar(A4.det()),
                "direction": list(map(scalar, direction.entries())),
                "H": scalar(slope(H)),
                "L": scalar(slope(L)),
            }
            report["recovery"] = {
                "determinant": scalar(B4.det()),
                "weights": list(map(scalar, decoder.entries())),
            }
        report[key] = {
            k: list(map(scalar, v))
            for k, v in (
                ("J", J),
                ("H", H),
                ("L", L),
                ("V", V),
                ("T", [a / b for a, b in zip(V, J, strict=True)]),
            )
        }
    return report


def all_receipts():
    with ctx.workprec(320):
        return {
            "input": check_natural(),
            "tail_bound": "1e-38",
            "negative": run(-3),
            "positive": run(1),
        }


if __name__ == "__main__":
    print(json.dumps(all_receipts(), indent=2))
