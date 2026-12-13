"""Account for a mobile companion on the A and B ordinary openings."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys
import networkx as nx
import numpy as np
import sympy as sp
from ...row_04.ordinary_signal.measure import SLOTS
from ..boundary_recoil import study as earlier
from ..independent_offset.study import chart, src, rnd, swap_term

HERE = Path(__file__).resolve().parent
PATHS = [[40, 44], [51, 49, 69, 71, 68, 34]]
H = F(1, 3)
OFFSET = F(4, 25)


def gradient(D, m, q):
    return np.array([F(int(v), m.den) for v in D.T @ (m.exact @ q)])


def cost(m, q):
    return F(int(q @ m.exact @ q), 18 * m.den)


def d2(m, i, j):
    G = m.exact
    return F(int(G[i, i] + G[j, j] - 2 * G[i, j]), 2 * m.den)


def trial(t, m, D, C, records, base, route, R, key):
    """Follow two moving regions, including the change of the observed location."""
    q, writes = records[key]
    q = q.copy()
    E = np.array([F(v, m.den) for v in base]) + writes.astype(object)
    B = np.array([F(0)] * len(t.areas))
    A = np.array(t.areas)
    assert (
        route[0] not in R and set(route).isdisjoint(R) and len(route) == len(set(route))
    )
    assert q[route[0]] == (-3 if key[1] == "U" else 0)
    g = gradient(D, m, q)
    W = cost(m, q)
    edges, faces = np.nonzero(C)

    def weights(owners):
        we = np.array([F((i in owners) + (j in owners), 2) for i, j in t.seams])
        return we, (abs(C).T @ we) / abs(C).sum(0).astype(object)

    def regional(b, w):
        return b[0] @ w[0] + b[1] @ w[1]

    wr = weights(R)
    store = []
    advect = []
    initial = earlier.budget(C, A, E, B)
    start = sum(map(sum, initial))

    def vec(x):
        return list(map(rnd, x))

    gain = [0, 0]
    u = route[0]
    wc = weights({u})
    track = [[regional(initial, w) for w in (wr, wc)]]
    for v in [*route[1:], None]:
        b = B - H * (C.T @ E) / A
        e = E + H * (C @ b)
        current = C[edges, faces] * E[edges] * (B + b)[faces] / 18
        for k, w in enumerate((wr, wc)):
            gain[k] += H * (w[0][edges] - w[1][faces]) @ current
        E, B = e, b
        if v is not None:
            j = t.seams.index(tuple(sorted((u, v))))
            tip = 4 if key[1] == "L" else 5
            d = swap_term(tip, 0).flux * (1 if u < v else -1)
            bill = (d * d + d * (2 * E[j] - H * (C[j] @ B))) / 18
            store.append(bill)
            assert q[v] == 0
            q[v], q[u] = q[u], q[v]
            E[j] += d
            assert (D @ E == q).all()
            updated = weights({v})
            post = earlier.budget(C, A, E, B)
            advect.append(regional(post, updated) - regional(post, wc))
            assert wr[0][j] == 0 and wc[0][j] == F(1, 2)
            wc = updated
            u = v
        track.append([regional(earlier.budget(C, A, E, B), w) for w in (wr, wc)])
    finish = sum(map(sum, earlier.budget(C, A, E, B)))
    assert finish - start == sum(store)
    assert track[-1][0] - track[0][0] == gain[0]
    assert track[-1][1] - track[0][1] == gain[1] + sum(store) / 2 + sum(advect)
    h = gradient(D, m, q) - g
    delta = h @ h / 18
    assert delta == (d2(m, route[0], u) if key[1] == "U" else 0)
    impulse = F(0)
    for i, j in zip(route, route[1:]):
        impulse += h[t.seams.index(tuple(sorted((i, j))))] * (1 if i < j else -1)
    assert impulse == 6 * delta
    end = cost(m, q)
    assert finish >= end
    return dict(
        key=key,
        work=vec(store),
        response=rnd(delta),
        voltage=rnd(impulse),
        stationary=rnd(end - W),
        radiation=rnd(finish - end - start + W),
        free=vec(gain),
        carried=vec(advect),
        track=[vec(z) for z in track],
    )


def analyse(t, m, D, C, layout, route):
    (u, v, x, y), pairs = layout
    _, records, base = src.open_source(t, D, m, layout)
    R = sorted({u, v, x, *sum(pairs, ())})
    assert y == route[0]
    others = sorted(set(range(80)) - set(R))
    graph = m.graph.subgraph(others)
    assert nx.is_connected(graph)
    Dr = D[R]
    inv = np.array(sp.Matrix(Dr @ Dr.T).inv().tolist(), object)
    inv = np.vectorize(F, otypes=[object])(inv)
    options = set(others)
    comparisons = []
    for k in "LU":
        n, p = [records[k + j][0] for j in "LU"]
        a, b = [Dr.T @ (inv @ q[R]) for q in (n, p)]
        N, P = a @ a / 18, b @ b / 18
        coeff = -(D @ b)[others] / 3
        assert sum(coeff) == 1
        basis = [(i, w) for i, w in zip(others, coeff, strict=True) if w]
        assert len(basis) == 7
        price = {}
        low = []
        high = []
        flags = abs(Dr).sum(0)
        for j in others:
            q = p.copy()
            q[y] += 3
            q[j] -= 3
            assert sum(q) == 0
            price[j] = cost(m, q)
            g = gradient(D, m, q)
            assert g @ g / 18 == price[j] and g @ b == b @ b
            low.append((sum(g[flags == 2] ** 2) / 18, j))
            high.append((sum(g[flags > 0] ** 2) / 18, j))
        assert max(low)[0] > min(high)[0]
        pairs_ok = {
            j for j in others if N > (price[y] + price[j]) / 2 - d2(m, y, j) / 4
        }
        options &= pairs_ok
        z = route[-1]
        assert z in pairs_ok
        bound = N - (price[y] + price[z]) / 2 + d2(m, y, z) / 4
        mat = [[d2(m, i, j) for i, _ in basis] for j, _ in basis]
        b0 = sum(w * price[i] for i, w in basis)
        corr = (
            sum(
                w * r * mat[i][j]
                for i, (_, w) in enumerate(basis)
                for j, (_, r) in enumerate(basis)
            )
            / 2
        )
        assert b0 - corr == P
        assert min(price.values()) > P + OFFSET > N
        comparisons.append(
            dict(
                letter=k,
                neutral=rnd(N),
                positive=rnd(P),
                neutral_full=rnd(cost(m, n)),
                first=rnd(price[y]),
                second=rnd(price[z]),
                lower=rnd(bound),
                least=rnd(min(price.values())),
                incompatible=[[i, rnd(v)] for v, i in (max(low), min(high))],
                support=[[i, rnd(w), rnd(price[i])] for i, w in basis],
                distances=[list(map(rnd, line)) for line in mat],
            )
        )
    out = sorted([nx.shortest_path_length(graph, y, i), i] for i in options)
    assert out[0] == [len(route) - 1, route[-1]]
    return dict(
        route=route,
        qualifying=out,
        placements=len(others),
        comparisons=comparisons,
        runs=[trial(t, m, D, C, records, base, route, set(R), key) for key in src.KEYS],
    )


def detect(t, f, path):
    """Measure signed route voltage differences from the moving lower and idle runs."""
    Z = f.phase ** SLOTS[:, None]
    mat = np.column_stack((np.ones(len(Z)), Z.real, Z.imag))
    weights = np.linalg.inv(mat)[0]
    assert np.linalg.norm(weights @ Z) < 1e-11 and abs(weights.sum() - 1) < 1e-11
    E = np.zeros(len(t.seams))
    B = np.zeros(len(t.areas))
    direction = E.copy()

    def advance():
        B[:] -= (f.c.T @ E) / f.area / 3
        E[:] += (f.c @ B) / 3

    for i, j in zip(path, path[1:]):
        advance()
        s = t.seams.index(tuple(sorted((i, j))))
        direction[s] = 1 if i < j else -1
        E[s] += 3 * direction[s]
    curve = []
    for n in range(2 + max(SLOTS)):
        advance()
        if n in SLOTS:
            curve.append(rnd(direction @ E))
        final = direction @ E
    pred = f.phase ** (max(SLOTS) + 1)
    held = np.r_[1, pred.real, pred.imag] @ np.linalg.solve(mat, curve)
    assert abs(held - final) < 1e-8
    return dict(
        rates=curve,
        held=rnd(final),
        inferred=rnd(weights @ curve / 6),
        gain=rnd(sum(abs(weights))),
    )


def run(mounted=False):
    t, m, D, f, archive = chart(mounted)
    raw = (earlier.HERE / "result.json").read_bytes()
    prev = json.loads(raw)
    assert (
        prev["manifest_sha256"] == src.prior.loc.src.PINS[0]
        and prev["archive_sha256"] == archive
    )
    cases = [
        analyse(t, m, D, f.c.astype(int), layout, path)
        for layout, path in zip((src.MAIN, src.REVERSE), PATHS, strict=True)
    ]
    for c in cases:
        det = detect(t, f, c["route"])
        assert abs(det["inferred"] - c["runs"][1]["response"]) < 1e-9
        c["detector"] = det
    return dict(
        slots=SLOTS.tolist(),
        release=prev["release"],
        manifest_sha256=prev["manifest_sha256"],
        archive_sha256=archive,
        prior_sha256=sha256(raw).hexdigest(),
        seed=prev["seed"],
        offset=rnd(OFFSET),
        cases=cases,
    )


if __name__ == "__main__":
    serial = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(serial)
    assert serial == path.read_text()
    print("All companion comparisons reproduced.")
