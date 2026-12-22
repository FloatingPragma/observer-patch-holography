"""Independent residual for the two endpoint timing equations, in the geometric basis."""

from itertools import product
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from ... import candidate as law
from ..flight.certificate import geometric, adj
from . import timed_pair as tp


def tensor(a, b):
    return acb_mat(
        [[a[i // 4, j // 4] * b[i % 4, j % 4] for j in range(16)] for i in range(16)]
    )


def trial(v):
    # Floats only propose a Hermitian trial matrix. Interpret each entry
    # as a dyadic number and re-evaluate its equation in a different basis.
    f = np.eye(4, dtype=complex)
    f[:3, :3] = law.FRAME[:3, :3]
    basis = np.kron(f, f)
    indices = [*product(range(3), repeat=2), (3, 3)]
    z = np.zeros((16, 16), complex)
    for x, ((i, k), (j, col)) in zip(v, product(indices, repeat=2), strict=True):
        z[4 * i + j, 4 * k + col] = x
    u = basis @ z @ basis.conj().T
    return acb_mat(((u + u.conj().T) / 2).tolist())


def check(mode):
    data, v = tp.solve(mode, certify=True)
    points = [(3, 4)] if mode == "race" else tp.STOCK
    h = {pt: trial(r) for pt, r in zip(points, v, strict=True)}
    eye, g, turns, projs = geometric()
    unit = tensor(eye, eye)
    gamma = (3 + arb(5).sqrt()) / 2
    rates = [(gamma - 3 - arb(n) / 2) / 16 for n in range(3)]

    def amp(n, ready):
        total = eye * 0
        for e, p in zip((arb(0), arb(1), gamma), projs, strict=True):
            x = (3 + arb(n) / 2 - e) / 16
            total += p * (acb(-x / 2, x).exp() if ready else (1 - (-x).exp()).sqrt())
        return total

    filters = {}
    for i, j in product((-1, 0, 1, 2), repeat=2):
        # Index -1 denotes an endpoint outside this particular opportunity.
        filters[i, j] = [
            tensor(a, b)
            for a in ([eye] if i == -1 else [amp(i, True), amp(i, False)])
            for b in ([eye] if j == -1 else [amp(j, True), amp(j, False)])
        ]
    g3 = tp.GRAPH
    assert law.BETA == 1 / 16 and law.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    assert g3.face_homes[0] == (0, 1, 2, 3, 4)
    assert sum({3, 4} <= set(f) for f in g3.face_homes) == 2
    edges = [tuple(map(int, p)) for p in g3.mesh.pair]
    active = {
        e: int(port)
        for e, port in zip(edges, g3.mesh.port, strict=True)
        if set(e) & {3, 4}
    }
    assert active == {(2, 3): 5, (0, 4): 5, (3, 4): 1, (3, 8): 0, (4, 7): 0}
    gates = {
        e: [
            tensor(turns[k][t] if 3 in e else eye, turns[k][1 - t] if 4 in e else eye)
            for t in (0, 1)
        ]
        for e, k in active.items()
    }
    # For just one endpoint the signs above are summed, so their order
    # is immaterial. The central edge always has opposite turns.
    first = mode == "first"
    for pt, x in h.items():
        i, j = pt.count(3), pt.count(4)

        def mask(e):
            return (i if 3 in e else -1, j if 4 in e else -1)

        def rate(e):
            return sum((rates[pt.count(a)] for a in e if a not in (3, 4)), arb(0)).exp()

        def pull(k, y):
            return adj(k) * y * k

        def loss(m):
            z = x
            for k in filters[m]:
                z = z - pull(k, x)
            return z

        # Single-end touches have 2 edges and one face. Both ends
        # participate in one edge and two faces. Other filters drop out.
        r = (loss((i, -1)) + loss((-1, j))) * 85 + loss((i, j)) * (55 if first else 80)
        for e, pair in gates.items():
            k = filters[mask(e)][0]
            r += pull(k, x * 2 - pull(pair[0], x) - pull(pair[1], x)) * (13 * rate(e))
        for e in edges:
            for a, b in (e, e[::-1]):
                if a not in pt:
                    continue
                q = list(pt)
                q.remove(a)
                dest = tuple(sorted(q + [b]))
                diff = x if mode == "race" else x - h[dest]
                r += pull(filters[mask(e)][0], diff) * (2 * rate(e))
        k = filters[i, j][0]
        gain = rate((0, 1, 2, 3, 4))
        if first:
            r += (x - pull(k, unit) * gain) * 25
        elif mode == "race":
            r += pull(k, x - unit) * (25 * gain)
        else:
            c = arb(1) if mode == "count" else rates[pt.count(1)].exp()
            r += (pull(k, x) * gain - unit * c) * 25
        assert all(abs(z) < arb("1e-10") for z in r.entries()), (pt, mode)
    # Read the trial at the two possible retained sectors of each endpoint.
    upper = acb_mat([[0], [0], [0], [1]])
    for i, j in product((0, 1), repeat=2):
        a, b = (g, upper)[i], (g, upper)[j]
        u = acb_mat([[a[k // 4, 0] * b[k % 4, 0]] for k in range(16)])
        assert abs((adj(u) * h[(3, 4)] * u)[0, 0] - float(data[i, j])) < arb("1e-12")
    assert 16 * arb("1e-10") / (25 * (-arb(1)).exp()) + arb("1e-12") < arb("2e-10")
    return len(h)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(128):
        return {k: check(k) for k in ("race", "first", "count", "ticks")}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
