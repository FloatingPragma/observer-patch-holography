"""Free turns within each appointment sequence, inferred from delivered thresholds."""

from itertools import product
import json

from flint import acb, acb_mat, arb, ctx

from ....unison_reply import front, packet
from ...elapsed import ambiguity as links, inverse as inv
from ..intact import runs

# A feasible allocation found by fitting two contrast components and then
# checked against the four raw decision intervals. No timing is a law input.
SHORTER = [
    ["0.4723262519085219", "0.4723262519085219"],
    ["0.03", "0.03", "0.03", "0.8546525038170438"],
    ["0.2909249379108627", "0.6090750620891373", "0.03", "0.03", "0.03"],
]


def operations(i, t, origin, detector):
    mesh = front.field.layout(i)
    slots = t["lab"][:3]
    words = front._words(i)[:3]
    gains = front._gains(mesh, words, slots)
    reads = inv.runs.readmask(words)
    keys = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    site = origin
    visits, ops = [], []
    for k, lab in enumerate(slots):
        pulse = inv.gates(mesh, t["lo"][k], t["hi"][k])
        if k == 0:
            U, E = pulse, [acb_mat(5, 5) for _ in pulse]
        turns, route = [], []
        j = 0
        while j < 3:
            peer = int(lab[site, j])
            e = keys[min(site, peer), max(site, peer)]
            move = bool(gains[k, e])
            op = pulse[e] if site < peer else inv.adj(pulse[e])
            route.append([site, peer, int(mesh.port[e]), move])
            if move:
                op = (U[e] if site < peer else inv.adj(U[e])) * op
                j = lab[peer].tolist().index(site)
                site = peer
            turns.append(op)
            j += 1
        if reads[k, site] != (k == 2):
            raise ValueError("unexpected reset")
        if k < 2:
            if words[k, site, -1] // 3 % 3 != 2 or (k == 1 and site != origin):
                raise ValueError("lost intact return")
            U, E = links.advance(mesh, U, E, gains[k])
        visits.append(route)
        ops.append(turns)
    if site != detector or site % 2:
        raise ValueError("wrong detector phase")
    return visits, ops


def split():
    axis = inv.axis(1, 1)
    axial = acb_mat(5, 5)
    for j, k in product(range(3), repeat=2):
        axial[j, k] = axis[j] * axis[k]
    return axial, inv.eye() - axial


def free(x):
    w = acb(0, -arb.pi() * x / 6)
    p, q = split()
    f = p + q * w.exp()
    f[3, 3] = f[4, 4] = (w * ((3 + arb(5).sqrt()) / 2)).exp()
    return f


def thresholds(ops, times):
    m = inv.eye()
    for row, x in zip(ops, times, strict=True):
        m = free(x[0]) * m
        for gate, t in zip(row, x[1:], strict=True):
            m = free(t) * gate * m
    return [abs(m[0, 0] + m[3, 3] * (1j**k)) ** 2 / 4 for k in range(4)]


def model(visits, ops):
    if visits != [
        [[0, 1, 1, True]],
        [[1, 2, 0, False], [1, 0, 1, True]],
        [[0, 1, 1, False], [0, 4, 5, True], [4, 3, 1, False], [4, 7, 0, False]],
    ]:
        raise ValueError("wrong axial reduction")
    # Only the opening axial crossing and two *stationary* axial pulses
    # commute here. The return crossing includes the evolved link.
    [a], [b, c], [d, e, f, g] = ops
    mats = (b * a, c, e * d, g * f, inv.eye())
    basis = split()
    rho = (3 + arb(5).sqrt()) / 2
    odd = (g * f * e * d * c * b * a)[3, 3]
    terms = []
    for bits in product((0, 1), repeat=5):
        m = inv.eye()
        for gate, bit in zip(mats, bits, strict=True):
            m = gate * basis[bit] * m
        freq = tuple((j - rho) * arb.pi() / 6 for j in bits)
        terms.append((m[0, 0].conjugate() * odd, freq))
    return terms


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def contrast(terms, x):
    return sum(c * acb(0, dot(f, x)).exp() for c, f in terms)


def support(terms):
    """Prove an upper bound on the imaginary residual over all permitted gaps."""
    nominal = [c * acb(0, 2 * f[0] + f[2]).exp() for c, f in terms]
    d = sum(v * acb(0, f[2]) for v, (_, f) in zip(nominal, terms, strict=True))
    # r=2-X, s=X+L+Y+Z+W-3. Bound the effect of L at fixed r,Z,W,s
    # by a Lipschitz constant times L. If X+L<=2 then L<=r.
    weights = [v / d for v in nominal]
    lip = sum(
        abs(a) * abs(f[1] - f[2]) for a, (_, f) in zip(weights, terms, strict=True)
    )
    freq = [(y - x, z - y, w - y, y) for _, (x, _, y, z, w) in terms]
    beta = arb(1) / 5
    if not lip < arb(23) / 1000:
        raise ValueError("Lipschitz bound")
    # Objective at L=0 plus beta*r. Precompute uniform Hessian bounds.
    columns = list(zip(*freq))
    H = [
        [
            sum(abs(a) * abs(b * c) for a, b, c in zip(weights, u, v, strict=True))
            for v in columns
        ]
        for u in columns
    ]
    base = sum(weights).imag
    epsilon = 1 / 32
    # Near the origin all three one-sided derivatives are strictly negative.
    for j in range(3):
        first = dot([a.real for a in weights], columns[j]) + (beta if j == 0 else 0)
        if not first + epsilon * sum(H[j]) < 0:
            raise ValueError("unresolved first derivative")
    # On the s-axis the first derivative vanishes exactly at s=0 by
    # normalization with d. The pure second derivative stays negative.
    curvature = -sum(a.imag * b**2 for a, b in zip(weights, columns[3], strict=True))
    third = sum(abs(a) * abs(b) ** 3 for a, b in zip(weights, columns[3], strict=True))
    if not curvature + epsilon * third < 0:
        raise ValueError("unresolved tangent")

    # Dyadic endpoints, exact in binary64. The depth cap guarantees enough
    # significand bits for every endpoint, centre and radius.
    todo = [([0, 0, 0, -3], [2, 6.25, 6.25, 3.25], 0)]
    visited = outside = polar = depth = 0
    while todo:
        lo, hi, k = todo.pop()
        if k > 40 or visited > 100000:
            raise ValueError("unresolved box")
        depth = max(depth, k)
        visited += 1
        if lo[1] + lo[2] > 1 + hi[0] + hi[3]:
            outside += 1
            continue
        if max(hi) <= epsilon and lo[3] >= -epsilon:
            polar += 1
            continue
        mid = [(x + y) / 2 for x, y in zip(lo, hi, strict=True)]
        r = [(y - x) / 2 for x, y in zip(lo, hi, strict=True)]
        v = [a * acb(0, dot(f, mid)).exp() for a, f in zip(weights, freq, strict=True)]
        grad = [dot([x.real for x in v], col) for col in columns]
        grad[0] += beta
        errors = [dot(row, r) for row in H]
        value = sum(v).imag - base + beta * mid[0]
        if value + dot(list(map(abs, grad)), r) + dot(errors, r) / 2 < 0:
            continue
        axis = max(range(4), key=lambda j: r[j] * float(abs(grad[j]) + errors[j]))
        for half in range(2):
            low, high = lo.copy(), hi.copy()
            (low if half else high)[axis] = mid[axis]
            todo.append((low, high, k + 1))
    return (
        sum(nominal),
        d,
        dict(
            visited=visited,
            outside=outside,
            polar=polar,
            depth=depth,
            omitted_derivative=inv.bounds(lip),
        ),
    )


def inference(visits, ops, data):
    z, d, result = support(model(visits, ops))
    a, b, c, e = [arb((x + y) / 2, (y - x) / 2 + inv.PADDING) for x, y in data]
    q = ((acb(a - c, e - b) - z) / d).imag
    tmin = inv.bounds(2 + q * 1000 / 177)[0]
    if not 1.9998 < tmin < 2:
        raise ValueError("time projection")
    return dict(
        **result,
        projection=inv.bounds(q),
        earliest_min=tmin,
        distance_max=inv.bounds((1 - (arb(tmin) / 2) ** 2).sqrt())[1],
        lapse_floor=inv.bounds(arb(tmin) / (2 * (arb(8) / 9).sqrt()))[0],
        late_distance_max=inv.bounds(2 - arb(tmin))[1],
        late_lapse_floor=inv.bounds((arb("0.4") + q) / arb("0.341"))[0],
    )


def report():
    rows = {}
    scans = runs.brackets(False) | runs.brackets(True)
    with ctx.workprec(144):
        for key, a, d, (i, t, _) in runs.panel():
            data = [list(scans[key, a, j]) for j in range(4)]
            visits, ops = operations(i, t, a, d)
            nominal = [[1] + [0] * len(row) for row in ops]
            times = [list(map(arb, x)) for x in SHORTER] if a == 5 else nominal
            row = dict(origin=a, detector=d, visits=visits, data=data)
            for name, gaps in (("nominal", nominal), ("check", times)):
                pred = thresholds(ops, gaps)
                if not all(x < v < y for (x, y), v in zip(data, pred, strict=True)):
                    raise ValueError("missed sign bracket")
                row[name] = [inv.bounds(x) for x in pred]
            if a == 0:
                row["support"] = inference(visits, ops, data)
            elif a == 5:
                row["shorter"] = SHORTER
                row["totals"] = [inv.bounds(sum(x)) for x in times]
            else:
                raise ValueError("origin")
            rows[str(key)] = row
    return dict(
        receipts=[packet.digest(runs.BOOK), packet.digest(runs.HOLD)], rows=rows
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
