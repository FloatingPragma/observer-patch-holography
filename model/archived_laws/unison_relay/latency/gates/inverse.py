"""Time a double before its return by cancelling the detector-side triplet."""

import json
import sys
from flint import arb, acb, acb_mat, ctx
from ....unison_reply import front, packet
from ...elapsed import inverse as inv
from ...elapsed.ambiguity import advance
from . import runs

FORECAST = runs.HERE / "forecast.json"


def limits(z):
    return [inv.bounds(z.real), inv.bounds(z.imag)]


def threshold(z, b):
    base = abs(b) ** 2 + abs(z / b) ** 2
    return [(base + 2 * (z * (1j**j)).real) / 4 for j in range(3)]


def read(data):
    def pad(pair):
        a, b = pair
        if b - a != 2**-runs.N:
            raise ValueError("resolution")
        return arb((a + b) / 2, (b - a) / 2 + inv.PADDING)

    p, q, r = map(pad, data)
    return acb(p - r, p + r - 2 * q)


def setup(sample):
    """No probability, sign, meter close, simulated hand or simulated link."""
    i, t, _ = sample["000"]
    m = front.field.layout(i)
    w = front._words(i)
    f = front._gains(m, w, t["lab"])
    edges = {tuple(row): k for k, row in enumerate(m.pair)}

    def pulses(key, k):
        u = sample[key][1]
        return inv.gates(m, u["lo"][k], u["hi"][k])

    first = pulses("000", 0)
    second, E = advance(m, first, [acb_mat(5, 5) for _ in first], f[0])
    third, _ = advance(m, second, E, f[1])
    expected = [
        [(5, 19, 68)],
        [(19, 5, 68), (5, 1, 70), (5, 15, 70)],
        [(5, 15, 68), (15, 10, 58), (10, 11, 40), (10, 14, 40)],
    ]
    site = 5
    fixed = inv.eye()
    last = pulses("000", 2)
    for k, row in enumerate(expected):
        j = 0
        actual = []
        while j < 3:
            peer = int(t["lab"][k, site, j])
            e = edges[min(site, peer), max(site, peer)]
            actual.append((site, peer, int(w[k, site, j])))
            if k == 2:
                fixed = (last[e] if site < peer else inv.adj(last[e])) * fixed
                if f[k, e]:
                    fixed = (third[e] if site < peer else inv.adj(third[e])) * fixed
            if f[k, e]:
                j = list(t["lab"][k, peer]).index(site)
                site = peer
            j += 1
        if actual != row:
            raise ValueError(actual)
    if site != 10 or [int(m.port[e]) for e in (8, 5, 21)] != [1, 5, 0]:
        raise ValueError("axis or detector changed")
    # Get each pulse separately. The 111 setting is not needed.
    mixed = [pulses(s, 1) for s in ("100", "010", "001")]
    base = pulses("000", 1)
    A = [
        inv.adj(second[8]) * inv.adj(u[8]) * first[8] * first[8]
        for u in (base, mixed[0])
    ]
    B = [inv.adj(u[5]) for u in (base, mixed[1])]
    C = [u[21] for u in (base, mixed[2])]
    for s, (_, u, _) in sample.items():
        for j, (side, e) in enumerate(runs.EDGES):
            label = ("lo", "hi")[side]
            src = ("100", "010", "001")[j] if s[j] == "1" else "000"
            if u[label][1, e] != sample[src][1][label][1, e]:
                raise ValueError("nonfactorial setting")
    axis = inv.axis(1, 1)
    p = acb_mat(5, 5)
    for r in range(3):
        for c in range(3):
            p[r, c] = axis[r] * axis[c]
    transverse = inv.eye() - p
    # The triplet block of B1-B0 has rank one. Take its first row.
    factors = [
        [
            ((B[1] - B[0]) * y * op * x)[0, 0]
            for y in (p, transverse)
            for x in (p, transverse)
        ]
        for op in A
    ]
    if not abs(factors[0][1]) > 0:
        raise ValueError("no B projection")
    doublet, nominal = {}, {}
    rho = (3 + arb(5).sqrt()) / 2

    def turn(n):
        return p + transverse * acb(0, -n * arb.pi() / 6).exp()

    for s in runs.ALL:
        a, b, c = map(int, s)
        doublet[s] = (fixed * C[c] * B[b] * A[a])[3, 3]
        if not abs(doublet[s]) > 0:
            raise ValueError("dark doublet")
        out = (fixed * turn(1) * C[c] * B[b] * A[a] * turn(2))[0, 0]
        nominal[s] = out.conjugate() * doublet[s] * acb(0, -rho * arb.pi() / 2).exp()
    return factors, doublet, nominal


def value(coeff, x, y):
    u = acb(0, -arb.pi() * x / 6).exp()
    v = acb(0, -arb.pi() * y / 6).exp()
    a, b, c, d = coeff
    return a + b * u + (c + d * u) * v


def cover(coeff):
    """Enclose every solution on the triangle. Eliminate X by unit modulus."""
    a, b, c, d = coeff
    const = abs(a) ** 2 + abs(c) ** 2 - abs(b) ** 2 - abs(d) ** 2
    cross = a.conjugate() * c - b.conjugate() * d
    stack = [(0, 0)]
    kept = []
    seen = 0
    while stack:
        n, depth = stack.pop()
        seen += 1
        h = arb(1) / (1 << depth)
        y = (2 * n + 1) * h + arb(0, h)
        v = acb(0, -arb.pi() * y / 6).exp()
        if not (const + 2 * (cross * v).real).contains(0):
            continue
        if depth < 21:
            stack.extend([(2 * n, depth + 1), (2 * n + 1, depth + 1)])
            continue
        if not abs(b + d * v) > 0:
            raise ValueError("singular phase")
        u = -(a + c * v) / (b + d * v)
        x = -6 * u.arg() / arb.pi()
        if not abs(u.arg()) < arb.pi() / 2:
            raise ValueError("unresolved branch")
        if not (x < 0 or x + y > 2):
            kept.append([inv.bounds(x), inv.bounds(y)])
    if not kept:
        raise ValueError("empty clock set")
    return dict(
        depth=21,
        visited=seen,
        retained=len(kept),
        x_min=min(x[0] for x, y in kept),
        x_max=min(2, max(x[1] for x, y in kept)),
        y_max=max(y[1] for x, y in kept),
    )


def analyse(data, sample):
    r, b, nominal = setup(sample)
    z = {s: read(row) for s, row in data.items()}
    a = {s: (q / b[s]).conjugate() for s, q in z.items()}

    def diff(i, k):
        return a[i + "1" + k] - a[i + "0" + k]

    def compare(k):
        d0, d1 = diff("0", k), diff("1", k)
        coeff = [d0 * v - d1 * u for u, v in zip(*r, strict=True)]
        if not value(coeff, 2, 0).contains(0):
            raise ValueError("nominal outside")
        if value(coeff, arb("1.99"), arb(".01")).contains(0):
            raise ValueError("early loss unresolved")
        return dict(
            ratio=limits(d1 / d0),
            timing=cover(coeff),
            shift=limits(value(coeff, arb("1.99"), arb(".01"))),
        )

    prediction = (
        a["101"] + diff("1", "0") / diff("0", "0") * diff("0", "1")
    ).conjugate() * b["111"]
    for s, row in data.items():
        if not all(
            lo < p < hi
            for (lo, hi), p in zip(row, threshold(nominal[s], b[s]), strict=True)
        ):
            raise ValueError("calibration", s)
    result = dict(
        data=data,
        first=compare("0"),
        prediction=limits(prediction),
        thresholds=[inv.bounds(p) for p in threshold(prediction, b["111"])],
        nominal=[inv.bounds(p) for p in threshold(nominal["111"], b["111"])],
    )
    if "111" in data:
        result.update(
            second=compare("1"),
            measured=limits(z["111"]),
            matches=prediction.overlaps(z["111"]),
        )
    return result


def report(held):
    data, sample = runs.brackets(False)
    with ctx.workprec(160):
        r = analyse(data, sample)
        r.update(
            training=packet.digest(runs.TRAIN[0]),
            reader=packet.digest(runs.HERE / "inverse.py"),
        )
        if not held:
            return r
        if r != json.loads(FORECAST.read_bytes()):
            raise ValueError("forecast changed")
        new, extra = runs.brackets(True)
        result = analyse({**data, **new}, {**sample, **extra})
        result.update(
            held=packet.digest(runs.HELD[0]), forecast=packet.digest(FORECAST)
        )
        return result


if __name__ == "__main__":
    print(
        json.dumps(
            report({"train": False, "held": True}[sys.argv[1]]),
            indent=1,
            allow_nan=False,
        )
    )
