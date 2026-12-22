"""Direct first-return intervals in geometric coordinates, independent of renewal.py."""

from types import SimpleNamespace
import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from ... import candidate as law
from ..radar import bounds
from . import location, reader

B = reader.SOURCE
REMOTE = ((1, 5), (3, 4), (6, 16))
LOCAL = ((0, 4), (8, 17), (9, 19), (10, 11))
WITNESS = (2, 7, 15)
CORE = (12, 14, 18, 13)


def renamed(sim, a):
    # The forward solver expects the sender at 0 with ports 1,4,6.
    # Only the home names change. Never rotate or relabel a hand axis.
    order = np.full(20, -1, int)
    order[[0, 1, 4, 6]] = np.r_[a, reader.arms(a)]
    order[order < 0] = np.setdiff1d(np.arange(20), order)
    name = np.argsort(order)
    mesh = SimpleNamespace(pair=name[sim.mesh.pair], port=sim.mesh.port)
    graph = SimpleNamespace(
        mesh=mesh, face_homes=[tuple(name[list(f)]) for f in sim.face_homes]
    )
    return graph, name


def real(v):
    assert v.imag.contains(0) and v.real.rad() < arb("1e-31")
    return v.real


def matrix(x):
    return arb_mat(np.asarray(x).tolist())


def take(x, rows, cols):
    return arb_mat([[x[int(i), int(j)] for j in cols] for i in rows])


def small(m, tol="1e-30"):
    assert all(abs(x) < arb(tol) for x in m.entries())


def rounded(v, places=14):
    return bounds.rounded(v, places)


def from_source(sim, a):
    graph, name = renamed(sim, a)
    p, _, r, density = bounds.return_blocks(graph, int(name[B]))
    P = arb_mat([[real(p[i, j]) for j in range(3)] for i in range(3)])
    ticks = arb_mat([[real(sum(r[i, j] for j in range(3)))] for i in range(3)])

    def question(i, h):
        if h == a:
            return arb(0)
        return (
            real(sum(density[9 * (int(name[h]) - 1) + j, i] for j in (0, 4, 8)))
            * 165
            / 1200
        )

    hold = arb_mat([[question(i, h) for h in range(20)] for i in range(3)])
    ready, _ = bounds.filters(bounds.geometric()[-1], 1)
    held = acb_mat(
        [[density[9 * (int(name[B]) - 1) + j, i] for i in range(3)] for j in range(9)]
    )
    marked = ready * held
    at_source = arb_mat(
        [[real(sum(marked[k, i] for k in (0, 4, 8))) * 165 / 1200] for i in range(3)]
    )
    return P, ticks, hold, at_source


def geometry(a):
    g = reader.ground(a)
    rows = reader.arms(a)
    f = reader.arms(B)
    e = matrix(g[rows]) / 60
    return (
        e,
        matrix(g[f]) / 60,
        matrix(g[np.ix_(rows, f)]) / 60,
        matrix(g[np.ix_(rows, rows)]) / 60,
    )


def check_inversion(a, data, d, q):
    P, ticks, hold, _ = data
    e, f, t, p0 = geometry(a)
    inv = t.inv()
    M = inv * (P - p0) * inv.transpose()
    h = (e + t * M * f) * (165 / (2 * d * q))
    for k in range(3):
        h[k, B] += ticks[k, 0] / d - sum(h[k, j] for j in range(20))
    small(h - hold, "1e-25")
    weights = take(h, range(3), reader.arms(B)).inv() * take(h, range(3), [B])
    return M, weights


def reverse_totals(data, edges, homes):
    def row(a, i, j):
        k = reader.arms(a).tolist().index(i)
        return data[a][2][k, j]

    return arb_mat([[row(a, i, j) + row(i, a, j) for j in homes] for a, i in edges])


def minor(data, edges, homes, noise):
    v = reverse_totals(data, edges, homes)
    delta = arb_mat([[arb(0, noise) for _ in homes] for _ in edges])
    err = v + delta
    for k in range(1, len(edges)):
        for j in range(len(homes)):
            err[k, j] -= err[0, j]
    for j in range(1, len(homes)):
        for k in range(len(edges)):
            err[k, j] -= err[k, 0]
    assert not err.det().contains(0)
    return dict(
        edges=edges,
        homes=homes,
        totals=[
            [rounded(v[k, j], 12) for j in range(len(homes))] for k in range(len(edges))
        ],
        determinant=rounded(v.det(), 24),
        absolute_error_per_sum=noise,
    )


def locate(data):
    sensors = location.LISTENERS
    pair = (6, 16)
    sums = reverse_totals(data, [pair], sensors).entries()
    errors = [location.reject_distance(b, sums) for b in range(20)]
    assert errors[B] < arb("1e-30")
    assert all(x > arb("6.37e-9") for b, x in enumerate(errors) if b != B)
    assert errors[12] < arb("6.38e-9")
    # Four of these readings can be exactly interpolated at other centres.
    for b in sensors[:4]:
        h = location.harmonic(b)[list(sensors[:4])]
        assert not arb_mat(h.tolist()).det().contains(0)
    links = reader.contacts()
    edges = [(a, i) for a in data for i in data if a < i and links[a, i]]
    assert len(edges) == 21
    for e in edges:
        actual = reverse_totals(data, [e], range(20)).entries()
        held = location.extend(B, [actual[j] for j in sensors[:3]])
        for i in range(20):
            if i != B:
                assert abs(held[i] - actual[i]) < arb("1e-30")
    return dict(
        pair=pair,
        homes=sensors,
        questions=[rounded(z, 13) for z in sums],
        smallest_false_bound=rounded(errors[12], 15),
    )


def certify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert law.MINIMUM2 == 6 and law.BETA == 1 / 16
    sim = law.LocalRepair([1] * 20, *law.graph())
    assert tuple(reader.arms(B)) == CORE[:3]
    assert set(
        map(
            int, sim.mesh.port[[i for i, pair in enumerate(sim.mesh.pair) if B in pair]]
        )
    ) == {0, 1, 5}
    remote = set(sum(REMOTE, ()) + location.LISTENERS)
    assert all(not remote.intersection(face) for face in sim.face_homes if B in face)
    with ctx.workprec(176):
        d = ((arb(5).sqrt() - 3) / 32).exp()
        q = d * (-arb(1) / 32).exp()
        data = {a: from_source(sim, a) for a in reader.senders()}
        held_rate = 3 * (-arb(7) / 32).exp() / (1 + 2 * (-arb(1) / 16).exp())
        for _, _, h, marks in data.values():
            rate = sum(marks.entries()) / sum(h[i, B] for i in range(3))
            assert abs(rate - held_rate) < arb("1e-30")
        _, n, h, marks = data[9]
        rates = [marks[i, 0] / h[i, B] for i in range(3)]
        assert rates[1] - rates[2] > arb("2.72e-6")
        paired = [
            [
                int(home),
                rounded(n[i, 0], 10),
                rounded(h[i, B], 10),
                rounded(marks[i, 0], 10),
                rounded(rates[i], 14),
            ]
            for i, home in enumerate(reader.arms(9))
        ]
        fits = {a: check_inversion(a, row, d, q) for a, row in data.items()}
        M, w = fits[0]
        out = {}
        for a in (2, 9):
            e, f, t, p0 = geometry(a)
            phat = p0 + t * M * t.transpose()
            h = (e + t * M * f) * (165 / (2 * d * q))
            hb = take(h, range(3), reader.arms(B)) * w
            P, ticks, holds, source = data[a]
            i = reader.arms(a).tolist().index(9 if a == 2 else 18)
            prediction = (sum(h[i, j] for j in range(20) if j != B) + hb[i, 0]) * d
            out[str(a)] = dict(
                launch=int(reader.arms(a)[i]),
                same=rounded(P[i, i], 16),
                same_static=rounded(phat[i, i], 16),
                ticks=rounded(ticks[i, 0], 12),
                ticks_static=rounded(prediction, 12),
                at_source=rounded(holds[i, B], 12),
                source_ticks=rounded(source[i, 0], 12),
                source_rate=rounded(source[i, 0] / holds[i, B], 14),
                source_static=rounded(hb[i, 0], 12),
            )
        return (
            dict(
                location=locate(data),
                source_by_launch=paired,
                remote=minor(data, REMOTE, WITNESS, "1e-10"),
                core=minor(data, LOCAL, CORE, "1e-10"),
                transfer=out,
            ),
            data,
        )


if __name__ == "__main__":
    import json

    print(json.dumps(certify()[0], indent=2))
