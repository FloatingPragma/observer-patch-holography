"""Four controlled sign thresholds bound how much time follows contact two."""

from functools import lru_cache
from itertools import combinations, product
import json
from flint import arb, acb, acb_mat, ctx
from ....unison_reply import front, packet
from ...elapsed import inverse as inv
from ..runs import edge
from . import runs

NOMINAL = (1, 0, 0, 0)
SPARE = ("0.965457268765456", "0.02", "0.018546794282444767", "0.02")


def factors(i, t):
    """All encounters touching the travelling hand, in its own recorded order."""
    mesh = front.field.layout(i)
    gates = inv.gates(mesh, t["lo"][0], t["hi"][0])
    lab = t["lab"][0]
    w = front._words(i)[0]
    site, j = 19, 0
    visits, ops = [], []
    while j < 3:
        peer = int(lab[site, j])
        code = int(w[site, j])
        if code // 27 == code // 3 % 3:
            raise ValueError("unexpected stationary appointment")
        e = edge(site, peer)
        visits.append([site, peer, e, int(mesh.port[e]), code])
        u = gates[e] if site < peer else inv.adj(gates[e])
        ops.append(u * u)  # Opening link and directed pulse coincide.
        site, j = peer, list(lab[peer]).index(site) + 1
    if site != 19 or [v[3] for v in visits] != [1, 0, 1, 0, 5]:
        raise ValueError("wrong path or axial port")
    return visits, ops


def model(ops):
    # Visits 1 and 3 use the free axis. Merge the two adjacent times at each.
    m = (ops[1] * ops[0], ops[3] * ops[2], ops[4], inv.eye())
    p = acb_mat(5, 5)
    n = inv.axis(1, 1)
    for a, b in product(range(3), repeat=2):
        p[a, b] = n[a] * n[b]
    split = (p, inv.eye() - p)
    rho = (3 + arb(5).sqrt()) / 2
    b = -1j * (m[2] * m[1] * m[0])[3, 3]
    terms = []
    for bits in product((0, 1), repeat=4):
        a = inv.eye()
        for op, bit in zip(m, bits, strict=True):
            a = op * split[bit] * a
        freq = tuple((d - rho) * arb.pi() / 6 for d in bits)
        terms.append((a[0, 0].conjugate() * b, freq))
    return terms, abs(b) ** 2


def dot(f, x):
    return sum(a * b for a, b in zip(f, x, strict=True))


def contrast(terms, x):
    return sum(c * acb(0, dot(f, x)).exp() for c, f in terms)


def thresholds(setup, x):
    terms, b2 = setup
    z = contrast(terms, x)
    base = b2 + abs(z) ** 2 / b2
    return [(base + 2 * (z * (1j**j)).real) / 4 for j in range(4)]


def certify(terms, obs):
    """Bound both components of (Z-Z0)/dT on the closed unit simplex."""
    z0 = contrast(terms, NOMINAL)
    d = sum(c * acb(0, f[0]).exp() * acb(0, f[0]) for c, f in terms)
    slope = arb(1) / 20
    weights = [abs(c / d) for c, _ in terms]

    @lru_cache(None)
    def vertex(x):
        phase = tuple(dot(f, x) for c, f in terms)
        z = sum(c * acb(0, a).exp() for (c, f), a in zip(terms, phase, strict=True))
        q = (z - z0) / d
        return q.real + slope * (1 - x[0]), -q.imag - arb(67) / 100, phase

    vertices = [tuple(int(i == j) for i in range(4)) for j in range(5)]
    stack = [(vertices, 0)]
    seen = polar = depth = 0
    pairs = list(combinations(range(5), 2))
    while stack:
        simplex, level = stack.pop()
        seen += 1
        depth = max(depth, level)
        values, other, phases = zip(*(vertex(x) for x in simplex))
        if NOMINAL in simplex:
            # Interpolate the affine tangent at the pole plus a convex
            # quadratic remainder. It suffices to check the other vertices.
            def upper(x, phase):
                linear = acb(0)
                err = arb(0)
                for (c, f), w, a in zip(terms, weights, phase, strict=True):
                    h = a - f[0]
                    linear += c * acb(0, f[0]).exp() * acb(0, h)
                    err += w * h * h / 2
                u = linear / d
                return (
                    u.real + slope * (1 - x[0]) + err < 0
                    and u.imag - err > -arb(67) / 100
                )

            if all(
                x == NOMINAL or upper(x, phase)
                for x, phase in zip(simplex, phases, strict=True)
            ):
                polar += 1
                continue
        else:
            # Error in barycentric interpolation <= half the variance of
            # each phase, bounded using its range on the simplex.
            err = arb(0)
            for w, col in zip(weights, zip(*phases), strict=True):
                width = max(x.upper() for x in col) - min(x.lower() for x in col)
                err += w * width * width / 8
            if all(v + err < 0 for v in values + other):
                continue
        if level >= 40 or seen > 50000:
            raise ValueError("unresolved simplex")
        i, j = max(
            pairs,
            key=lambda pair: sum(
                (a - b) ** 2 for a, b in zip(simplex[pair[0]], simplex[pair[1]])
            ),
        )
        mid = tuple((a + b) / 2 for a, b in zip(simplex[i], simplex[j]))
        for k in (i, j):
            stack.append((simplex[:k] + [mid] + simplex[k + 1 :], level + 1))
    proj = ((obs - z0) / d).real
    return dict(
        vertices=vertex.cache_info().currsize,
        visited=seen,
        depth=depth,
        pole_leaves=polar,
        projection=inv.bounds(proj),
        earliest_min=inv.bounds(1 + proj / slope)[0],
        remaining_max=inv.bounds(-proj / slope)[1],
    )


def circle(visits, t, setup, obs, data, cert):
    """Retrospective gap controls on the crossing phase alone."""
    alpha = sum(
        (arb(float(t["lo"][0, e])) - arb(float(t["hi"][0, e]))) * (1 if a < b else -1)
        for a, b, e, _, _ in visits
    ) / (6 * arb(12).sqrt())
    if not 6 * alpha < arb.pi() < 7 * alpha:
        raise ValueError("principal angle")
    terms, b2 = setup
    z0 = contrast(terms, NOMINAL)
    d = sum(c * acb(0, f[0]).exp() * acb(0, f[0]) for c, f in terms)
    excluded = {}
    for g in range(-5, 5):
        q = (obs * acb(0, (g - 5) * alpha).exp() - z0) / d
        if not (q.real > 0 or q.imag < -arb(67) / 100):
            raise ValueError("unresolved gap")
        excluded[str(g)] = [inv.bounds(q.real), inv.bounds(q.imag)]
    # Feasible witnesses obtained by fitting the two components, then
    # checked against all four raw thresholds without padding.
    witnesses = {
        "-6": [
            "0.09096169580004937",
            "0.008932402058409597",
            "0.18516902924106507",
            "0.0570693214445236",
        ],
        "6": [
            "0.26143350745172467",
            "0.2752665461057223",
            "0.28329654483363553",
            "0.13995442837230804",
        ],
    }
    controls = {}
    for g, ds in witnesses.items():
        x = list(map(arb, ds))
        shift = acb(0, (5 - int(g)) * alpha).exp()
        p = thresholds(([(c * shift, f) for c, f in terms], b2), x)
        if not (
            all(a > 0 for a in x)
            and sum(x) < 1
            and all(a < v < b for v, (a, b) in zip(p, data, strict=True))
        ):
            raise ValueError("alternative")
        controls[g] = dict(times=ds, thresholds=[inv.bounds(v) for v in p])
    radius = (1 - arb(cert["earliest_min"]) ** 2).sqrt() / alpha
    return dict(
        angle=inv.bounds(alpha),
        radius_ceiling=inv.bounds(radius)[1],
        excluded=excluded,
        alternative=controls,
    )


def report():
    inventory = runs.inventory()
    brackets = runs.brackets()
    seed, home, _, (i, t, _) = next(runs.panel())
    data = [list(brackets[seed, home, j]) for j in range(4)]
    with ctx.workprec(144):
        visits, ops = factors(i, t)
        setup = model(ops)
        margins = [arb((a + b) / 2, (b - a) / 2 + inv.PADDING) for a, b in data]
        obs = acb(margins[0] - margins[2], margins[3] - margins[1])
        certificate = certify(setup[0], obs)
        periodic = circle(visits, t, setup, obs, data, certificate)
        cases = {}
        for name, x in (
            ("nominal", NOMINAL),
            ("even", [arb(n) / 6 for n in (2, 2, 1, 1)]),
            ("extra", [arb(a) for a in SPARE]),
        ):
            p = thresholds(setup, x)
            cases[name] = dict(
                times=[inv.bounds(arb(a)) for a in x],
                total=inv.bounds(sum(map(arb, x))),
                thresholds=[inv.bounds(a) for a in p],
                inside=all(a < v < b for v, (a, b) in zip(p, data, strict=True)),
                excluded=any(
                    not v.overlaps(m) for v, m in zip(p, margins, strict=True)
                ),
            )
        if not (
            cases["nominal"]["inside"]
            and cases["extra"]["inside"]
            and cases["even"]["excluded"]
        ):
            raise ValueError("time controls")
    return dict(
        receipts=packet.digest(runs.BOOK),
        inventory=inventory,
        visits=visits,
        data=data,
        certificate=certificate,
        periodic=periodic,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
