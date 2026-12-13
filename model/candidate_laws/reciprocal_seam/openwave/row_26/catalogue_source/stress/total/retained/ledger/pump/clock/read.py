"""Price the four parked drives with the additive mode clock on all completions."""

import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from math import comb, isqrt
from pathlib import Path

from sympy import Matrix

from .. import read as pump

HERE = Path(__file__).resolve().parent
DEG = 24


@dataclass(frozen=True)
class Band:
    mid: Q
    rad: Q = Q(0)

    def __add__(self, other):
        return Band(self.mid + other.mid, self.rad + other.rad)

    def __sub__(self, other):
        return self + other * (-1)

    def __mul__(self, q):
        return Band(self.mid * q, self.rad * abs(q))

    def upper(self):
        return abs(self.mid) + self.rad

    def limits(self):
        scale = 10**6
        return [
            str(Q(((self.mid - self.rad) * scale) // 1, scale)),
            str(Q(-(((-self.mid - self.rad) * scale) // 1), scale)),
        ]


def coeff(k):
    return Q(4**k, (2 * k + 1) * comb(2 * k, k))


def cosine(j):
    return (2 if j else 1) * sum(
        coeff(k) * Q(comb(2 * k, k + j), 16**k) for k in range(j, DEG + 1)
    )


COS = [cosine(j) for j in range(DEG + 1)]
TAIL = Q(1, 3 * 4**DEG)
assert sum(COS) == sum(coeff(k) / 4**k for k in range(DEG + 1))


def stream(p, C, A, x):
    # T_j(K/4.5-I)x. Never call K on a vector touching an unknown face.
    z = [x]
    ia = A.inv()
    while len(z) <= DEG and not any(
        t and min(a, b) < 0
        for t, a, b in zip(z[-1], p["left"], p["right"], strict=True)
    ):
        y = C * (ia * (C.T * z[-1])) * Q(2, 9) - z[-1]
        z.append(y if len(z) == 1 else 2 * y - z[-2])
    return z


def bound(z, t):
    # T_i T_j=(T_(i+j)+T_|i-j|)/2. The tail uses ||T||<=1.
    moments = []
    for j in range(min(DEG + 1, len(z) + len(t) - 1)):
        i = min(j, len(z) - 1)
        v = Q(z[i].dot(t[j - i]))
        if 0 < i < j:
            v = 2 * v - moments[abs(2 * i - j)]
        moments.append(v)
    n = Q(z[0].dot(z[0]) * t[0].dot(t[0]))
    norm = Q(isqrt(n.numerator * n.denominator) + 1, n.denominator)
    assert norm**2 >= n
    return Band(
        sum(a * b for a, b in zip(COS, moments)),
        (TAIL + sum(COS[len(moments) :])) * norm,
    )


def variations(words):
    # Lead and return writes matter if the other side acts between them.
    center = pump.BASE + 1363
    colors = {pump.BASE + i for i in [1360, 1361, 1362]}

    def one(word, cols):
        stock = {
            k: 5
            if k == center
            else 1
            if k in cols or k in colors
            else 6
            if k == pump.r.A
            else 0
            if k == pump.r.B
            else 4
            for e in word
            for k in e
        }
        start = stock.copy()
        size = 0
        for i, j in word:
            s = pump.r.swap_term(stock[i], stock[j])
            stock[i], stock[j] = s.left, s.right
            size += abs(s.flux)
        assert stock == start
        return size

    return [
        max(
            one(row["positive_exchanges"][::sign], c)
            for c in pump.r.MATCHED
            for sign in [1, -1]
        )
        for row in words
    ]


def run(full=False):
    raw = json.loads((pump.HERE / "readings.json").read_bytes())
    assert pump.run(full) == raw
    p, C, A = pump.chart()
    owners = set(
        json.loads((pump.ledger.HERE / "readings.json").read_bytes())["cut"]["owners"]
    )
    mask = Matrix([int({t[0], t[3]} <= owners) for t in p["taps"]])
    B, words = pump.circuits(p, C, owners)
    sizes = variations(words)
    assert sizes == [12, 12, 16, 48, 14, 26, 20]
    # Only face 2 meets both sides. Its two pieces have squared norms 14 and 48.
    h = C[:, 2].multiply_elementwise(mask)
    assert h.dot(h) == 14 and C[:, 2].dot(C[:, 2]) == 62 and A[2, 2] == 19
    assert all(
        not C[i, j] or j in (0, 1, 2, 3)
        for i, x in enumerate(mask)
        if x
        for j in range(C.cols)
    )
    assert all(not C[i, j] for i, x in enumerate(mask) if not x for j in (0, 1, 3))

    def seq(v):
        return stream(p, C, A, v)

    base, d = pump.drives(C, A)
    a, b = base[0] / 9, base[3] / 9
    y = base[1] - 9 * b
    z = base[2] - 9 * a
    py = y.multiply_elementwise(mask)
    pz = z.multiply_elementwise(mask)
    assert pz == -8 * h and y - py == -19 * (C[:, 2] - h)
    spent = (bound(seq(a), seq(pz)) - bound(seq(py), seq(b))) * Q(1, 4)
    stored = Band(sum(coeff(k) / 6**k for k in range(DEG + 1)), TAIL) * 722
    assert spent.mid - spent.rad > 1039 and spent.mid + spent.rad < 1041
    assert 814 < stored.mid - stored.rad < stored.mid + stored.rad < 815

    streams = [seq(B[:, i]) for i in range(B.cols)]
    cross = {
        (i, j): bound(streams[i], streams[j]) for i in range(3) for j in range(3, 7)
    }
    assert all((1 if j != 3 else -1) * x.mid > x.rad for (_, j), x in cross.items())
    # ||(I-sK)^(-1)||_infinity <= 3/2, rank-one crossing /19,
    # integral of s=(1-v^2)/36 on the unit interval gives 1/54.
    entry = Q(3, 2) ** 2 / (19 * 54)
    assert entry == Q(1, 456)
    results = []
    for path in raw["paths"]:
        delta = Band(Q(0))
        spread = Q(0)
        extra = Q(0)
        for row in path["history"]:
            t = row["t"]
            x = row["repetitions"]
            expected = (
                base[t] + (path["m"] if t == 2 else path["n"] if t == 3 else 0) * d
            )
            assert B * Matrix(x) == expected
            if t == 0:
                assert not any(x[:3]) or not any(x[3:])
                continue
            for (i, j), v in cross.items():
                q = v * Q(x[i] * x[j], 36)
                delta += q
                spread += q.upper()
            # Each overlapping pair starts when the second member starts.
            # A circuit can start during at most one circuit of the other side.
            counts = [abs(a) for a in x]
            inc = sum(counts[i] * sizes[i] for i in range(3))
            out = sum(counts[i] * sizes[i] for i in range(3, 7))
            extra += entry * (inc * max(sizes[3:]) + out * max(sizes[:3])) / 36
        first = spent + delta
        last = spent - delta
        assert first.mid - first.rad > 450 and last.mid - last.rad > 1590
        assert spent.mid - spent.rad - spread - extra > 256
        results.append(
            dict(
                m=path["m"],
                n=path["n"],
                interior_first=first.limits(),
                exterior_first=last.limits(),
                any_circuit_order=(spent + Band(0, spread)).limits(),
                any_swap_merge=(spent + Band(0, spread + extra)).limits(),
            )
        )
    return dict(
        release=raw["release"],
        run=raw["run"],
        manifest_sha256=raw["manifest_sha256"],
        degree=DEG,
        known_degrees=[len(a) - 1 for a in streams],
        absolute_writes=sizes,
        clock_energy=stored.limits(),
        symmetric_outside=spent.limits(),
        symmetric_inside=(stored - spent).limits(),
        circuit_cross_terms={f"{i},{j}": v.limits() for (i, j), v in cross.items()},
        outside_by_order=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified additive work and all order bounds.")
    else:
        print(json.dumps(result, indent=2))
