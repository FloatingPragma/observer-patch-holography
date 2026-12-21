"""Independent ball-arithmetic residual in the geometric basis. No inverse is trusted."""

from math import prod
from flint import acb, acb_mat, arb, ctx

from model.candidate_laws.duet import candidate as law


def adj(m):
    return m.conjugate().transpose()


def geometric():
    """Reconstruct the three lower turns without the numerical eigensystem."""
    phi = (arb(5).sqrt() + 1) / 2
    eye = acb_mat([[int(i == j) for i in range(4)] for j in range(4)])
    triplet = eye * 1
    triplet[3, 3] = 0
    turns = {}
    for port, v in ((0, [0, 1, phi]), (1, [1, phi, 0]), (5, [phi, 0, 1])):
        x, y, z = [t / (1 + phi * phi).sqrt() for t in v]
        n = acb_mat([[x], [y], [z], [0]])
        cross = acb_mat([[0, -z, y, 0], [z, 0, -x, 0], [-y, x, 0, 0], [0, 0, 0, 0]])
        p = (triplet - n * adj(n) - cross * acb(0, 1)) * arb("0.5")
        turns[port] = [
            eye + p * acb(arb(3).sqrt() / 2 - 1, arb(sign) / 2) for sign in (-1, 1)
        ]
        if port == 1:
            ground = n
    top = eye - triplet
    proj = ground * adj(ground)
    return eye, ground, turns, [proj, triplet - proj, top]


def trial_table(v):
    """Each rounded matrix entry supplies an exact dyadic trial, with Hermitian symmetry."""
    f = law.FRAME[:3, :3]
    rotated = f @ v[:, :9].reshape(-1, 3, 3) @ f.conj().T
    table = []
    for a, b in zip(rotated, v[:, 9], strict=True):
        h = acb_mat(4, 4)
        for i in range(3):
            h[i, i] = float(a[i, i].real)
            for j in range(i):
                h[i, j] = complex(a[i, j])
                h[j, i] = h[i, j].conjugate()
        h[3, 3] = float(b.real)
        table.append(h)
    return table


def check(points, v, reader, control):
    """All offers on a whole sphere, grouped by the two homes they affect."""
    with ctx.workprec(112):
        eye, g, turns, projections = geometric()
        stocks = trial_table(v)
        values = dict(zip(points, stocks, strict=True))
        graph = law.LocalRepair([1] * 20, *law.graph())
        assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.BETA == 1 / 16
        assert law.MINIMUM2 == 6
        assert graph.face_homes[0] == (0, 1, 2, 3, 4) and graph.face_homes[7] == (
            2,
            3,
            8,
            9,
            18,
        )
        contacts = {}
        neighbors = [[] for _ in range(20)]
        for edge, port in zip(graph.mesh.pair, graph.mesh.port, strict=True):
            a, b = map(int, edge)
            neighbors[a].append(b)
            neighbors[b].append(a)
            if 3 in edge:
                contacts[b if a == 3 else a] = int(port)
        assert contacts == {2: 5, 4: 1, 8: 0}
        assert all(len(set(row)) == len(row) == 3 for row in neighbors)
        assert all(sum(i in f for f in graph.face_homes) == 3 for i in (3, 4))
        assert sum(3 in f and 4 in f for f in graph.face_homes) == 2
        m = len(points[0])
        gamma = (arb(5).sqrt() + 3) / 2
        rates, channels = [], []
        for i in range(m + 1):
            y = acb_mat(4, 4)
            w = acb_mat(4, 4)
            for score, p in zip((0, 1, gamma), projections, strict=True):
                x = (arb(6 + i) / 2 - score) / 16
                y += p * acb(-x / 2, x).exp()
                w += p * (1 - (-x).exp()).sqrt()
            rates.append(((gamma - arb(6 + i) / 2) / 16).exp())
            channels.append((y, w))
        floor = 50 * ((4 * gamma - 15 - arb(m) / 2) / 16).exp()
        assert floor > 34
        for point, h in values.items():
            amounts = [point.count(a) for a in range(20)]
            p = [rates[i] for i in amounts]
            r, w = channels[amounts[3]]
            # When 4 stops, only 165-80t weight of 3's measurements
            # survives. t is the stop probability conditional on touching 4.
            t = {"first": 1, "tick": p[4], "winner": 0}[reader]
            residual = (adj(r) * h * r + adj(w) * h * w - h) * (165 - 80 * t) - h * (
                165 * t
            )
            # Corrections to the all-ready branch. First do moves not
            # touching 3, then apply its ready filter once to all the rest.
            touched = acb_mat(4, 4)
            for a in set(point):
                for b in neighbors[a]:
                    if reader != "winner" and 4 in (a, b):
                        continue
                    changed = list(point)
                    changed.remove(a)
                    new = values[tuple(sorted(changed + [b]))]
                    if 3 in (a, b):
                        touched += (new - h) * (2 * p[b if a == 3 else a])
                    else:
                        residual += (new - h) * (2 * p[a] * p[b])
            if not control:
                for j, port in contacts.items():
                    if reader != "winner" and j == 4:
                        continue
                    for u in turns[port]:
                        touched += (adj(u) * h * u - h) * (13 * p[j])
            a0 = prod(p[i] for i in (0, 1, 2, 4))
            a7 = prod(p[i] for i in (2, 8, 9, 18))
            if reader == "winner":
                touched += (eye - h) * (25 * a7) - h * (25 * a0)
            else:
                touched += eye * (5 * a0) - h * (25 * a7)
            residual += adj(r) * touched * r
            assert sum(abs(z) for z in residual.entries()) < floor / 10**13
        result = {}
        for spare in (None,) if m == 2 else (4, 8):
            key = (2, 3) if spare is None else (2, 3, spare)
            h = values[key]
            a = h[3, 3]
            b = (adj(g) * h * g)[0, 0]
            numbers = {}
            for name, z in (("upper", a), ("lower", b), ("tag03", (a + b) / 2)):
                quoted = round(float(z.real), 14)
                assert abs(z - quoted) < arb(1) / 10**14
                numbers[name] = quoted
            result[str(spare)] = numbers
        return result
