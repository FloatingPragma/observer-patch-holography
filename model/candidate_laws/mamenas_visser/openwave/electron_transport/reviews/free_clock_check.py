"""Outward-rounded local damping bound and readback of the true stopping-clock experiment."""

import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
S = 2**56


class Bounds:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def q(x):
        if isinstance(x, Bounds):
            return x
        v = F(x) * S
        return Bounds(math.floor(v), math.ceil(v))

    def __add__(self, other):
        y = self.q(other)
        return Bounds(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bounds(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + -self.q(y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        z = self.q(y)
        vs = (self.lo * z.lo, self.lo * z.hi, self.hi * z.lo, self.hi * z.hi)
        return Bounds(min(vs) // S, -((-max(vs)) // S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        z = self.q(y)
        assert z.lo > 0
        return self * Bounds((S * S) // z.hi, -((-S * S) // z.lo))

    def root(self):
        assert self.lo >= 0
        a, b = math.isqrt(self.lo * S), math.isqrt(self.hi * S)
        return Bounds(a, b + int(b * b < self.hi * S))

    def mid(self):
        return (self.lo + self.hi) / (2 * S)


def arctan(a):
    terms = [F((-1) ** k, (2 * k + 1) * a ** (2 * k + 1)) for k in range(32)]
    b = sum(terms)
    return Bounds(Bounds.q(b).lo, Bounds.q(b + F(1, 65 * a**65)).hi)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def trans(a):
    return list(zip(*a))


def prod(a, b):
    return [[dot(x, y) for y in trans(b)] for x in a]


def native():
    q = Bounds.q
    pi = 16 * arctan(5) - 4 * arctan(239)
    g = (1 - q(5).root()) / 2
    vs = [
        [q(x) for x in a]
        for a in (
            (0, 1, g),
            (1, g, 0),
            (-1, -g, 0),
            (0, -1, -g),
            (1, -g, 0),
            (g, 0, 1),
            (-g, 0, -1),
            (-1, g, 0),
            (0, 1, -g),
            (g, 0, -1),
            (-g, 0, 1),
            (0, -1, g),
        )
    ]
    identity = [[q(i == j) for j in range(3)] for i in range(3)]
    rotations = {}

    def one(a, b):
        key = (a, b)
        if key not in rotations:
            x, y = vs[a], vs[b]
            v = [
                -pi / 5 * (q(2).root() * (u + z) / 4 + t / 4)
                for u, z, t in zip(x, y, cross(x, y))
            ]
            k = [[q(0), -v[2], v[1]], [v[2], q(0), -v[0]], [-v[1], v[0], q(0)]]
            norm = dot(v, v)
            assert norm.hi < 2 * S
            coeff = []
            for shift in (1, 2):
                power = q(1)
                z = q(0)
                for j in range(14):
                    z += power * q(F((-1) ** j, math.factorial(2 * j + shift)))
                    power *= norm
                # Alternating Taylor terms, from j=14 on, decrease in
                # magnitude for ||v||² < 2. Enclose the first omitted term.
                err = q(F(2**14, math.factorial(28 + shift))).hi
                coeff.append(Bounds(z.lo - err, z.hi + err))
            square = prod(k, k)
            rotations[key] = [
                [
                    identity[i][j] + coeff[0] * k[i][j] + coeff[1] * square[i][j]
                    for j in range(3)
                ]
                for i in range(3)
            ]
        return rotations[key]

    return vs, one


def contraction(neighbors, vs, turn):
    q = Bounds.q
    ir = q(1) / q(2).root()
    iz = q(1) / q(6).root()
    five = [
        [[s if i == j else q(0) for j in range(3)] for i, s in enumerate(vals)]
        for vals in ((ir, -ir, q(0)), (iz, iz, -2 * iz))
    ]
    three = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for sign, bas in ((1, five), (-1, three)):
            a = [[q(0) for _ in range(3)] for _ in range(3)]
            a[i][j], a[j][i] = ir, sign * ir
            bas.append(a)
    lows = []
    for basis in (five, three):
        certified = S
        for p in range(12):
            axis = vs[p]
            n = [x / dot(axis, axis).root() for x in axis]
            zero = next(i for i, x in enumerate(axis) if x.lo == x.hi == 0)
            u = [q(i == zero) for i in range(3)]
            Q = trans([u, cross(n, u), n])
            local = [prod(prod(Q, a), trans(Q)) for a in basis]
            gram = [[q(0) for _ in basis] for _ in basis]
            for j in neighbors[str(p)]:
                r, t = turn(p, j), turn(j, p)
                diff = []
                for a in local:
                    b, c = prod(prod(r, a), trans(r)), prod(prod(t, a), trans(t))
                    diff.append([b[i][j] - c[i][j] for i in range(3) for j in range(3)])
                for i in range(len(basis)):
                    for j in range(len(basis)):
                        gram[i][j] += dot(diff[i], diff[j]) / 20
            certified = min(
                certified,
                min(
                    row[i].lo
                    - sum(
                        max(abs(x.lo), abs(x.hi)) for j, x in enumerate(row) if j != i
                    )
                    for i, row in enumerate(gram)
                ),
            )
        lows.append(certified / S)
    assert lows[0] > 0.0377 and lows[1] > 0.0187
    return lows


def resolve(k):
    a = [
        [F(1, 2), F(1, 2), 0, 0],
        [F(1, 10), F(7, 10), F(1, 5), 0],
        [0, F(1, 5), F(7, 10), F(1, 10)],
        [0, 0, F(1, 2), F(1, 2)],
    ]
    # Row t = e0 P (2I−P)^−1. Solve the transpose system for this first row.
    m = [[2 * (i == j) - a[j][i] for j in range(4)] + [a[0][i]] for i in range(4)]
    for i in range(4):
        div = m[i][i]
        m[i] = [F(x) / div for x in m[i]]
        for j in range(4):
            if j != i:
                scale = m[j][i]
                m[j] = [a - scale * b for a, b in zip(m[j], m[i])]
    return sum(row[-1] for row in m[k:])


def starting_donors(formation, neighbors, turn):
    edges = [(i, j) for i in range(12) for j in neighbors[str(i)] if i < j]
    result = {}
    for level, samples in formation["levels"].items():
        for c in samples["cells"]:
            raw = {k: bytes.fromhex(v) for k, v in c["cell_bytes_hex"].items()}
            word = int.from_bytes(raw["internal"][:2], "little") & 4095
            if word.bit_count() != 1:
                continue
            p = word.bit_length() - 1
            v = [1.0, 0.0, 0.0]

            def apply(edge):
                nonlocal v
                v = [dot(row, v) for row in turn(*edge)]

            for phase in range(2):
                signs = int.from_bytes(
                    raw["internal"][2:6] if phase == 0 else raw["internal2"][:4],
                    "little",
                )
                for idx in range(30) if phase == 0 else reversed(range(30)):
                    if p in edges[idx] and signs >> idx & 1:
                        apply(edges[idx])
                for i, j in enumerate(c["peers"]):
                    if j["port"] == p:
                        pair = (p, j["peer_port"])
                        if c["cell"] > j["peer_cell"]:
                            pair = pair[::-1]
                        bits = raw["external" if phase == 0 else "external2"][i]
                        for t in range(4):
                            if bits >> t & 1:
                                apply(pair)
            result[f"{level}/{c['cell']}/{p}"] = v
    return result


def archived(p, expected):
    b = p.read_bytes()
    assert hashlib.sha256(b).hexdigest() == expected
    return json.loads(gzip.decompress(b))


def audit(root):
    d = archived(
        root / "row_03/free_carried_clock/counts.json.gz",
        "2a52dbd5410a0c91e9c4d759ba1a630450b7ff5cb306e5669ab444ac3aef0cc5",
    )
    f = archived(
        root / "row_04/sphere_coincidence/formation.json.gz",
        "417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa",
    )
    near = d["neighbors"]
    vs, turn = native()
    defect = contraction(near, vs, turn)
    print(
        "certified local-defect lower bounds, real symmetric and imaginary antisymmetric",
        defect,
    )
    print("negative-tick norm bounds", [math.sqrt(1 - x) for x in defect])
    print("encounter norm bounds", [(1 + math.sqrt(1 - x)) / 2 for x in defect])

    def rotation(a, b):
        return [[x.mid() for x in row] for row in turn(a, b)]

    donor = starting_donors(f, near, rotation)
    far = resolve(2)
    total = [0, 0]
    observed = [0, 0]
    spread = []
    exposure = [0, 0]
    for lab in d["labs"]:
        assert lab.keys() == donor.keys()
        for key, panel in lab.items():
            p = int(key.rsplit("/", 1)[-1])
            for i, (clock, pred) in enumerate(
                (("encounter", 0), ("negative", float(far)))
            ):
                hist = panel["curves"][f"{clock}/1/parked"]
                den = sum(hist)
                assert den == d["starts"]
                count = sum(
                    v for j, v in enumerate(hist) if j // 18 not in [p, *near[str(p)]]
                )
                assert abs(count / den - pred) <= math.sqrt(
                    math.log(2 * 10000 / 0.01) / (2 * den)
                )
                total[i] += count
            rows = []
            for i, (events, end, terminal) in enumerate(panel["paths"]):
                if i % 2:
                    assert terminal // 9 == 0
                    continue
                cursor = p
                u = donor[key].copy()
                for nxt, reverse, negative, moved in events:
                    if negative:
                        edge = (nxt, cursor) if reverse else (cursor, nxt)
                        u = [dot(row, u) for row in rotation(*edge)]
                    cursor = nxt if moved else cursor
                assert cursor == end and sum(e[2] for e in events) == 8
                rows.append(((1 - dot(u, donor[key]) ** 2) / 2, terminal // 9))
            ordered = sorted(enumerate(rows), key=lambda x: (x[1][0], x[0]))
            spread.append(ordered[-1][1][0] - ordered[0][1][0])
            for j, (_, (prob, m)) in enumerate(ordered):
                group = int(j >= 16)
                observed[group] += m
                exposure[group] += 1
    print(
        "first stopping tick beyond one seam",
        str(far),
        total,
        "per clock",
        36 * d["starts"],
    )
    print(
        "same eight negative ticks, high and low path readings",
        observed,
        exposure,
        "smallest predicted within-donor/lab spread",
        min(spread),
    )
    assert min(spread) > 0.40
    diff = observed[1] / exposure[1] - observed[0] / exposure[0]
    bound = math.sqrt(math.log(2 / 0.01) / 2 * (1 / exposure[0] + 1 / exposure[1]))
    assert diff > bound
    print("paired-design path-class difference", diff, "99 percent halfwidth", bound)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("openwave", nargs="?", type=Path, default=ROOT)
    audit(ap.parse_args().openwave)
