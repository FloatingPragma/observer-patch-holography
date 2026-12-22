"""Delivered offer contrasts and contacts to two independent elapsed rotations."""

import json
from flint import acb, acb_mat, arb, ctx
from ...unison_reply import front, packet
from ..watch.ratio import bounds
from . import runs

PADDING = 1.0e-9


def eye():
    return acb_mat([[int(a == b) for b in range(5)] for a in range(5)])


def adj(m):
    return m.conjugate().transpose()


def axis(port, sign):
    g = (1 + sign * arb(5).sqrt()) / 2
    row = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1)}[port]
    return [x / (1 + g * g).sqrt() for x in row]


def port_rays(port):
    n = axis(port, 1)
    x, y, z = n
    cross = ((0, -z, y), (z, 0, -x), (-y, x, 0))
    p, q = acb_mat(5, 5), acb_mat(5, 5)
    for a in range(3):
        for b in range(3):
            p[a, b] = acb(int(a == b) - n[a] * n[b], -cross[a][b]) / 2
    u, v, w = axis(port, -1)
    q[3, 3], q[4, 4] = (1 + w) / 2, (1 - w) / 2
    q[3, 4], q[4, 3] = acb(u, -v) / 2, acb(u, v) / 2
    return p, q


def gates(mesh, lo, hi):
    rays = {j: port_rays(j) for j in (0, 1, 5)}
    ans = []
    for port, a, b in zip(mesh.port, lo, hi, strict=True):
        x = (arb(float(a)) - arb(float(b))) / arb(12).sqrt()
        z = acb(0, x).exp() - 1
        p, q = rays[int(port)]
        ans.append(eye() + p * z + q * z.conjugate())
    return ans


def next_links(mesh, first, flow):
    # Right derivatives from the other four recorded links of each pentagon.
    accum = [acb_mat(5, 5) for _ in first]
    for corners, ids, reverse in mesh.rings:
        for edges, rev in zip(ids, reverse, strict=True):
            if len(edges) != 5:
                raise ValueError("L0 only")
            links = [
                adj(first[e]) if back else first[e]
                for e, back in zip(edges, rev, strict=True)
            ]
            for k, e in enumerate(edges):
                cyclic = links[k:] + links[:k]
                if rev[k]:
                    cyclic = cyclic[1:] + cyclic[:1]
                product = eye()
                for m in cyclic:
                    product = m * product
                accum[e] = accum[e] + product * ((-6 if rev[k] else 6) * arb(1) / 5)
    y = acb_mat(5, 5)
    for k in range(5):
        y[k, k] = acb(0, 1) / (3 if k < 3 else -2)
    result = []
    for u, f, g in zip(first, flow, accum, strict=True):
        g = (g - adj(g)) * (arb(1) / 2)
        g = g - eye() * (g.trace() / 5)
        electric = y * int(f) - g * (arb(1) / 3)
        result.append(u * (electric * (arb(1) / 3)).exp())
    return result


def transport(i, t, a, b):
    """Return two measured transport factors. Neither signs nor time values enter."""
    if set(t) != {"lo", "hi", "lab"} or any(len(v) != 2 for v in t.values()):
        raise ValueError("only the two active openings and appointments")
    mesh = front.field.layout(i)
    index = {tuple(p): j for j, p in enumerate(mesh.pair)}
    w = front._words(i)[:2]
    gains = front._gains(mesh, w, t["lab"])
    mask = runs.readmask(w)
    home, legs, out = a, [], []
    for k, lab in enumerate(t["lab"]):
        pulse = gates(mesh, t["lo"][k], t["hi"][k])
        if k == 0:
            links = pulse
        else:
            links = next_links(mesh, links, gains[0])
        op = eye()
        j = 0
        while j < 3:
            peer = int(lab[home, j])
            edge = index[tuple(sorted((home, peer)))]
            forward = home < peer
            op = (pulse[edge] if forward else adj(pulse[edge])) * op
            if gains[k, edge]:
                op = (links[edge] if forward else adj(links[edge])) * op
                legs.append((k + 1, home, peer))
                j = list(lab[peer]).index(home)
                home = peer
            j += 1
        if home != (b, a)[k] or mask[k, home] != bool(k):
            raise ValueError("unexpected reset or path")
        out.append(op)
    return out, legs


def model(ops, home):
    x, y = ops
    n = axis(1, 1)
    p = acb_mat(5, 5)
    for i in range(3):
        for j in range(3):
            p[i, j] = n[i] * n[j]
    split = p, eye() - p
    b = (y * x)[3, 3] * (-1j if home % 2 else 1)
    rho = (3 + arb(5).sqrt()) / 2
    w = arb.pi() / 6
    terms = []
    for i in range(2):
        for j in range(2):
            a = (y * split[j] * x * split[i])[0, 0]
            terms.append(
                (a.conjugate() * b, acb(0, -w * (rho - i)), acb(0, -w * (rho - j)))
            )
    return terms, abs(b) ** 2


def contrast(terms, x, y):
    z, dx, dy = acb(0), acb(0), acb(0)
    for c, u, v in terms:
        q = c * (u * x + v * y).exp()
        z += q
        dx += u * q
        dy += v * q
    return z, dx, dy


def probabilities(setup, x, y):
    terms, b2 = setup
    if not b2 > 0:
        raise ValueError("dark doublet")
    z = contrast(terms, x, y)[0]
    base = b2 + abs(z) ** 2 / b2
    return [(base + 2 * (z * (1j**j)).real) / 4 for j in range(4)]


def measurement(brackets):
    def pad(pair):
        a, b = pair
        if b - a != 2**-runs.N or not 0 <= a < b <= 1:
            raise ValueError("threshold depth")
        return arb((a + b) / 2, (b - a) / 2 + PADDING)

    p0, p1, p2 = map(pad, brackets)
    return acb(p0 - p2, p0 + p2 - 2 * p1), 2 * (p0 + p2), p0 + p2 - p1


def hull(ranges):
    return [min(row[0] for row in ranges), max(row[1] for row in ranges)]


def strip(terms, target):
    # Bound both mixed terms uniformly and subdivide the full sum interval.
    # Only applied with a checked negligible coefficient, never by a rank tolerance.
    uncertainty = abs(terms[1][0]) + abs(terms[2][0])
    if not uncertainty < arb("1e-20"):
        return None
    h = arb(0, uncertainty)
    possible = target + acb(h, h)
    leaves = []
    visited = 0
    todo = [(0, 0)]
    while todo:
        i, d = todo.pop()
        visited += 1
        w = arb(21) / (5 << d)
        s = (i + arb(1) / 2) * w + arb(0, w / 2)
        z = sum(terms[k][0] * (terms[k][1] * s).exp() for k in (0, 3))
        if z.overlaps(possible):
            if d == 20:
                leaves.append(bounds(s))
            else:
                todo.extend([(2 * i, d + 1), (2 * i + 1, d + 1)])
    total = hull(leaves)
    return dict(
        depth=20,
        visited=visited,
        boxes=len(leaves),
        strips=leaves,
        out=[0, total[1]],
        back=[0, total[1]],
        total=total,
    )


def cover(setup, observed, depth=12):
    """Outer cover by quadtree with interval Taylor tests, no chosen root."""
    target, base, _ = observed
    terms, b2 = setup
    special = strip(terms, target)
    if special is not None:
        return special
    span = arb(21) / 10
    queue = [(0, 0, 0)]
    visited = 0
    leaves = []
    while queue:
        i, j, d = queue.pop()
        visited += 1
        r = span / (2 << d)
        x, y = (2 * i + 1) * r, (2 * j + 1) * r
        z, u, v = contrast(terms, x, y)
        delta = target - z
        # All second partials are bounded by (rho*pi/6)^2 < 2.
        eps = arb(0, 4 * r * r)
        h = arb(0, r)
        dx, dy = delta.real + eps, delta.imag + eps
        if not (u.real * h + v.real * h).overlaps(dx) or not (
            u.imag * h + v.imag * h
        ).overlaps(dy):
            continue
        det = u.real * v.imag - u.imag * v.real
        m, n, s = h, h, 2 * h
        if not det.contains(0):
            a = (v.imag * dx - v.real * dy) / det
            b = (u.real * dy - u.imag * dx) / det
            pair = ((v.imag - u.imag) * dx + (u.real - v.real) * dy) / det
            if not (h.overlaps(a) and h.overlaps(b) and s.overlaps(pair)):
                continue
            m, n, s = h.intersection(a), h.intersection(b), s.intersection(pair)
        if d < depth:
            for child in range(4):
                queue.append((2 * i + child // 2, 2 * j + child % 2, d + 1))
            continue
        estimate = z + u * m + v * n + acb(eps, eps)
        if not (
            estimate.overlaps(target)
            and (abs(estimate) ** 2 + b2 * b2).overlaps(base * b2)
        ):
            continue
        leaves.append(
            dict(
                cell=[i, j],
                out=bounds(x + m),
                back=bounds(y + n),
                total=bounds(x + y + s),
            )
        )
    if not leaves:
        raise ValueError("no compatible time pair")
    return dict(
        depth=depth,
        visited=visited,
        boxes=len(leaves),
        leaves=leaves,
        **{
            label: hull([row[label] for row in leaves])
            for label in ("out", "back", "total")
        },
    )


def factors(arm, a, b):
    i, t, _ = arm
    op, path = transport(i, {key: t[key][:2] for key in ("lo", "hi", "lab")}, a, b)
    return model(op, a), path


def report():
    scans = runs.brackets(False)
    rows = {}
    with ctx.workprec(144):
        for seed, a, b, arm in runs.panel():
            setup, path = factors(arm, a, b)
            training = [scans[seed, a, j] for j in range(3)]
            obs = measurement(training)
            pred = probabilities(setup, 1, 1)
            for (lo, hi), p in zip(training, pred[:3], strict=True):
                if not lo - PADDING < p < hi + PADDING:
                    raise ValueError((seed, a, b, training, pred))
            z, u, v = contrast(setup[0], 1, 1)
            rows[str(seed)] = dict(
                origin=a,
                mid=b,
                path=path,
                training=training,
                thresholds=[bounds(p) for p in pred],
                fourth=bounds(obs[2]),
                jacobian=bounds(u.real * v.imag - v.real * u.imag),
                doublet=bounds(setup[1]),
                result=cover(setup, obs),
            )
    return dict(
        training=packet.digest(runs.BOOK),
        inverse=packet.digest(runs.HERE / "inverse.py"),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
