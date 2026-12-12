"""The first law measured by electric differences and magnetic flux on a disk."""

from pathlib import Path
import argparse
import json
from functools import lru_cache
from flint import arb, arb_mat, ctx, fmpq

HERE = Path(__file__).resolve().parent


def radius2(x, y):
    return x * x + x * y + y * y


def orbit(x, y):
    points = set()
    for _ in range(6):
        points.add((x, y))
        points.add((y, x))
        x, y = -y, x + y
    return tuple(sorted(points))


def axes(R):
    return [
        orbit(x, y) for x in range(R + 1) for y in range(x + 1) if radius2(x, y) <= R**2
    ]


def kernels(period, R, price=False):
    assert 3 * R < period
    w = [arb.cos_pi_fmpq(fmpq(2 * i, period)) for i in range(period)]
    n = period // 2 + 1
    cos = arb_mat([[w[(a * b) % period] for a in range(period)] for b in range(n)])
    sin = arb_mat(
        [
            [arb.sin_pi_fmpq(fmpq(2 * a * b, period)) for a in range(period)]
            for b in range(n)
        ]
    )
    x, y = arb_mat(period, period), arb_mat(period, period)
    if price:
        energy = arb_mat(period, period)
    for i in range(period):
        for j in range(period):
            if i or j:
                lam = 6 - 2 * (w[i] + w[j] + w[i - j])
                x[i, j] = ((1 - lam / 36) / lam).sqrt() / 2
                y[i, j] = 1 / (4 * x[i, j])
                if price:
                    theta = 2 * (lam.sqrt() / 6).asin()
                    energy[i, j] = lam * theta / (6 * theta.sin())

    def table(M):
        a = (cos * M) * cos.transpose()
        b = (sin * M) * sin.transpose()

        @lru_cache(None)
        def kernel(i, j):
            i, j = ((z + period // 2) % period - period // 2 for z in [i, j])
            e, f = abs(i), abs(j)
            return (a[e, f] - (1 if i * j >= 0 else -1) * b[e, f]) / period**2

        return kernel

    if price:
        return table(x), table(y), table(energy)
    return table(x), table(y)


def blocks(orbits, kernels):
    # D6-invariant part of the blank. Mean q and summed p on each orbit.
    k = len(orbits)
    Q, P = arb_mat(k, k), arb_mat(k, k)
    for i, A in enumerate(orbits):
        x, y = A[0]
        for j in range(i + 1):
            B = orbits[j]
            q, p = (sum(f(x - u, y - v) for u, v in B) for f in kernels)
            Q[i, j] = Q[j, i] = q / len(B)
            P[i, j] = P[j, i] = p * len(A)
    return Q, P


def packet(orbits, r, m):
    return [
        ((1 - arb(radius2(*o[0])) / r**2) ** (2 * m - 1)).sqrt()
        if radius2(*o[0]) < r**2
        else arb(0)
        for o in orbits
    ]


def work(orbits, f):
    phase = {z: v for o, v in zip(orbits, f, strict=True) for z in o if v != 0}
    edges = set()
    for x, y in phase:
        for i, j in ((1, 0), (0, 1), (-1, 1)):
            edges.add(((x, y), (x + i, y + j)))
            edges.add(((x - i, y - j), (x, y)))
    electric = arb(0)
    moment = arb(0)
    for a, b in sorted(edges):
        diff = phase.get(a, 0) - phase.get(b, 0)
        weight = diff * diff / 6
        electric += weight
        moment += weight * radius2(a[0] + b[0], a[1] + b[1]) / 4
    return electric, moment / electric


def local(Q, P, f):
    k = Q.nrows()
    T = arb_mat(
        [[int(i == j) - int(j == k - 1) for j in range(k)] for i in range(k - 1)]
    )
    S = arb_mat([[int(i == j) for j in range(k)] for i in range(k - 1)])
    e = arb_mat([[1] * k])
    v = S * P * e.transpose()
    return (
        T * Q * T.transpose(),
        S * P * S.transpose() - v * v.transpose() / (e * P * e.transpose())[0, 0],
        T * f,
    )


def slope(X, Y, f, magnetic=None, audit=None):
    vals, left, right = (X * Y).eig(left=True, right=True)
    weights = []
    for z in vals:
        assert z.imag.contains(0) and z.real > arb(1) / 4, z
        v = 2 * z.real.sqrt()
        weights.append(((v + 1) / (v - 1)).log() / v)
    if audit is not None:
        audit.update(
            min_occupation=float(min(z.real.sqrt() - arb(1) / 2 for z in vals)),
            max_gain=float(max(weights)),
        )
    A = f.transpose() * Y * right
    B = left * f

    def contract(A, B):
        return [
            sum(w * (A[i, j] * B[j, i]).real for j, w in enumerate(weights))
            for i in range(A.nrows())
        ]

    base = contract(A, B)
    if magnetic is None:
        return base
    correction = contract(magnetic.transpose() * right, left * X * magnetic)
    return [a + b for a, b in zip(base, correction, strict=True)]


def single(orbits, n, m):
    # Even time pulse on a single face at the centre. Evaluate exactly
    # as a polynomial of the Laplacian. Use units sqrt(kappa).
    from fractions import Fraction

    directions = orbit(1, 0)
    e = {(0, 0): Fraction(1)}

    def twice(z):
        a = {p: 4 * v / 3 for p, v in z.items()}
        for (x, y), v in z.items():
            for i, j in directions:
                q = (x + i, y + j)
                a[q] = a.get(q, 0) + v / 9
        return a

    w = e.copy()
    h = e
    k = {p: v / 2 for p, v in twice(h).items()}
    for j in range(1, n):
        weight = 2 * Fraction(n * n - j * j, n * n) ** m
        for p, v in k.items():
            w[p] = w.get(p, 0) + weight * v
        nxt = twice(k)
        for p, v in h.items():
            nxt[p] -= v
        h, k = k, nxt
    assert w.keys() <= {z for o in orbits for z in o}

    def value(o):
        v = w.get(o[0], Fraction(0))
        assert all(w.get(z, 0) == v for z in o)
        return arb(v.numerator) / v.denominator * (arb(n) / 18).sqrt()

    return [value(o) for o in orbits]


PERIODS = (192, 384)
RADII = (6, 8, 10, 12, 16, 20)
SIZES = (5, 7, 9, 11, 15)


def offsets(rings, streams):
    # One step on either side of the electric midpoint.
    index = {z: i for i, o in enumerate(rings) for z in o}
    lap = arb_mat(len(rings), len(rings))
    for i, o in enumerate(rings):
        x, y = o[0]
        lap[i, i] = 6
        for dx, dy in orbit(1, 0):
            j = index.get((x + dx, y + dy))
            if j is not None:
                lap[i, j] -= 1
            else:
                assert all(streams[i, t] == 0 for t in range(streams.ncols()))
    m = lap * streams
    multiplicities = arb_mat(
        [
            [len(o) if j == i else 0 for j in range(len(rings))]
            for i, o in enumerate(rings)
        ]
    )
    flux = -multiplicities * m / 3
    assert all(
        sum(flux[j, i] for j in range(len(rings))).contains(0)
        for i in range(streams.ncols())
    )
    return streams - m / 18, flux


def measurements(period):
    blank = kernels(period, max(RADII))
    result = {}
    for R in RADII:
        rings = axes(R)
        Q, P = blocks(rings, blank)
        trials = {"tight": packet(rings, 1, 3)}
        for r in SIZES:
            if r >= R:
                continue
            for m in (3, 4):
                trials[f"disk/{r}/{m}"] = packet(rings, r, m)
                trials[f"line/{r}/{m}"] = single(rings, r, m)
        f = arb_mat(list(trials.values())).transpose()
        follow, push = offsets(rings, f)
        all_q = arb_mat(list(trials.values()) + follow.transpose().tolist()).transpose()
        all_p = arb_mat([[arb(0)] * len(trials) + t for t in push.tolist()[:-1]])
        X, Y, g = local(Q, P, all_q)
        audit = {}
        slopes = slope(X, Y, g, all_p, audit)
        count = sum(map(len, rings))
        re = (count * arb(3).sqrt() / 2 / arb.pi()).sqrt()
        rows = {}
        for idx, (name, v) in enumerate(trials.items()):
            ds = slopes[idx]
            energy, second = work(rings, v)
            reduced = ds / energy / arb.pi() / arb(6).sqrt()
            assert min(t.rel_accuracy_bits() for t in [energy, ds, reduced]) >= 64
            ratio = (
                6
                * re
                * (ds - slopes[idx + len(trials)])
                / energy
                / arb.pi()
                / arb(6).sqrt()
            )
            assert ratio.rel_accuracy_bits() > 60
            rows[name] = dict(
                later=float(slopes[idx + len(trials)]),
                curvature=float(ratio),
                slope=float(ds),
                energy=float(energy),
                moment=float(second),
                length=float(reduced),
                target=float(re - second / re),
            )
        result[str(R)] = dict(
            faces=count,
            radius=float(re),
            orbits=len(rings),
            spectrum=audit,
            readings=rows,
        )
    return result


PAIRS = ((6, 12), (8, 16), (10, 20), (12, 20), (16, 20))


def compare(data):
    result = {}
    for a, b in PAIRS:
        A, B = data[str(a)], data[str(b)]
        r, s = A["radius"], B["radius"]
        rates = {}
        for name, entry in A["readings"].items():
            other = B["readings"][name]
            assert entry["energy"] == other["energy"]
            first, last = entry["length"], other["length"]
            rates[name] = dict(
                pair=(s * last - r * first) / (s * s - r * r),
                gain=r * (last - first) / (s - r),
                simple=(b * last - a * first) / (b * b - a * a),
            )
        result[f"{a}/{b}"] = rates
    return result


def run():
    with ctx.workdps(160):
        result = {}
        for n in PERIODS:
            data = measurements(n)
            result[str(n)] = dict(data=data, pairs=compare(data))
        return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    obj = run()
    if p.parse_args().verify:
        import math

        def check(a, b):
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                for key in a:
                    check(a[key], b[key])
            else:
                assert math.isclose(a, b, rel_tol=2e-12)

        check(obj, json.loads((HERE / "readings.json").read_text()))
        print("Verified the c5 disk slopes, work and nested comparisons.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
