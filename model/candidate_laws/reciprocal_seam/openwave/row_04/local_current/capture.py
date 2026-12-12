"""One local oscillator reads a single free line on the Level 202 register."""

from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from math import sqrt, exp, gcd
from cmath import rect

import sympy as sp
from ..confined_birth import acquire as registered
from ..material_signal import measure as prior

HERE = Path(__file__).parent
U = 10**10
WAITS = (0, 1, 13, 150, 1024)
K = 7
NU = sqrt(K * (1 - K / 36))
R = 1 - K / 18 - 1j * NU / 3
S = sp.Rational
COUPLINGS = [
    (1, 0),
    (0, S(7299, 6064)),
    (S(6064, 5103), -S(166021, 95508)),
    (0, S(4941, 3032)),
    (-1, S(38244879, 36772096)),
]


def seq(couplings):
    """Basis e,v,G,Q,P in canonical contact units. Read immediately at last pulse."""
    x, v, g, q, p = [sp.eye(5).row(i) for i in range(5)]
    for n, (a, b) in enumerate(couplings):
        v, q, p = v - a * q - b * p, q + b * (x + g), p - a * (x + g)
        if n + 1 < len(couplings):
            v = sp.expand(v - S(7, 9) * x)
            x = sp.expand(x + v)
    return sp.Matrix.vstack(x, v, g, q, p)


def shortest():
    b, c, d, e, f = sp.symbols("b c d e f")
    # First pulse nonzero. Either the second axis is independent or
    # parallel, including zero. Allow arbitrary later pulses.
    choices = [
        ([(1, 0), (0, b), (c, d), (e, f)], (b, c, d, e, f)),
        ([(1, 0), (b, 0), (c, d), (e, f)], (b, c, d, e, f)),
    ]
    for pulses, parameters in choices:
        poly = list(seq(pulses)[3:, 2:])
        assert list(sp.groebner(poly, *parameters, order="grevlex")) == [1]
    exact = seq(COUPLINGS)
    form = sp.diag(sp.Matrix([[0, 1], [-1, 0]]), 0, sp.Matrix([[0, 1], [-1, 0]]))
    assert exact * form * exact.T == form
    assert exact[3:, 2:] == sp.zeros(2, 3)
    assert exact[:2, :2] == sp.zeros(2)
    assert exact[3:, :2].det() == 1

    def data(M):
        return [[str(x) for x in row] for row in M]

    return dict(
        pulses=data(COUPLINGS),
        transfer=data(exact.tolist()),
        inverse=data(exact[3:, :2].inv().tolist()),
    )


def release(a, b, angle):
    """Compare two coherent branches on one contact. b is the other writes."""
    u = R * b
    d = (R - 1) * a
    v = u + d
    # z is the branch phase *including* the inner product.
    z = rect(exp(-(abs(d) ** 2) / 2), angle)
    phase = rect(1, angle - (u.conjugate() * v).imag)
    norm = 2 * (1 - z.real)
    photon = (
        abs(v * phase * exp(-(abs(v) ** 2) / 2) - u * exp(-(abs(u) ** 2) / 2)) ** 2
        / norm
    )
    mixed = (abs(u) ** 2 * exp(-(abs(u) ** 2)) + abs(v) ** 2 * exp(-(abs(v) ** 2))) / 2
    # Predicted outgoing mean of the annihilation operator, with the
    # physical sign convention of the two opposite endpoint reports.
    mean = (u + v - z * v - z.conjugate() * u) / norm
    return [round(U * h) for h in (norm / 8, photon, mixed)] + [
        round(U * (R**n * mean).real) for n in WAITS
    ]


def rows(mounted=False):
    if mounted:
        assert registered.mounted() == 292
    readings = []
    for row, p, j, writes in registered.cases():
        a, b, k, shared, na, nb, _, _, edges = row
        assert k == K
        g = gcd(na, nb)
        N = Q(na * (nb // g) ** 2 + nb * (na // g) ** 2, 6)
        d = [v[7] for v in edges]
        # Fit no line. Check the projection and all neighbours anew.
        u = [nb // g, -na // g] + [0] * (len(p["ids"]) - 2)
        turns = [0] * len(u)
        for z, left, r in zip(
            d, p["left"][: len(d)], p["right"][: len(d)], strict=True
        ):
            assert u[left] - u[r] == z and r >= 0
            turns[left] += z
            turns[r] -= z
        assert all(
            6 * x == K * y * z for x, y, z in zip(turns, p["corners"], u, strict=True)
        )
        X = d[j] * writes[j]
        projection = Q(d[j] ** 2, K * N)
        assert projection in (Q(2, 7), Q(3, 14))
        norm = sqrt(36 * K * float(N) * NU)
        others = sorted(set(writes) - {j})
        records = []
        for bits in product((0, 1), repeat=len(others)):
            other = sum(d[i] * writes[i] * bit for i, bit in zip(others, bits))
            bare = [((other + t * X) / norm) ** 2 for t in (0, 1)]
            records.append(
                dict(
                    bits=list(bits),
                    other=other,
                    bare=[round(U * h * exp(-h)) for h in bare],
                    plain=release(X / norm, other / norm, -1 / 12),
                    corrected=release(X / norm, other / norm, 0.0),
                )
            )
        readings.append(
            dict(
                faces=[a, b],
                owners=[edges[j][0], edges[j][3]],
                write=writes[j],
                archived=edges[j][6],
                N=int(N),
                X=X,
                projection=str(projection),
                others=others,
                patterns=records,
            )
        )
    assert len(readings) == 26 and sum(len(z["patterns"]) for z in readings) == 41
    return readings


def compact(mounted=False):
    f = registered.HERE / "records.json"
    record = json.loads(f.read_bytes())
    return dict(
        manifest_sha256=record["manifest_sha256"],
        prior_sha256=prior.src.digest(f),
        register=record["register"],
        waits=list(WAITS),
        **shortest(),
        contacts=rows(mounted),
    )


# Each count row is [stays, stays with one, marked stays, marked with one].
def trials(contacts):
    import numpy as np
    from math import log

    rng = np.random.default_rng(2026121704)
    N = 2**22
    settings = 41 * len(WAITS) * 4
    least = U
    most = 0
    total = 0
    for r in contacts:
        for w in r["patterns"]:
            for label in ("plain", "corrected"):
                h, one, mark = w[label][:3]
                q = []
                for _ in WAITS:
                    a = int(rng.binomial(N, h / U))
                    b = int(rng.binomial(a, one / U))
                    c = int(rng.binomial(N, 0.25))
                    d = int(rng.binomial(c, mark / U))
                    q.append([a, b, c, d])
                    total += 2 * N
                    err = sqrt(log(2 * settings / 0.01) / 2)
                    if label == "corrected":
                        least = min(least, int(U * (b / a - err / sqrt(a))))
                    most = max(most, int(U * (d / c + err / sqrt(c))) + 1)
                w[label + "_counts"] = q
    return dict(
        seed=2026121704,
        attempts=N,
        settings=settings,
        total=total,
        lower=least,
        upper=most,
    )


def edge_work():
    # Exact face continuity on all 26 contrasts with both adjacent sides identified.
    result = []
    for row, p, j, writes in registered.cases():
        a, b, k, s, na, nb, _, _, edges = row
        g = gcd(na, nb)
        n = Q(na * (nb // g) ** 2 + nb * (na // g) ** 2, 6)
        d = [e[7] for e in edges]
        rim = sum(x * x for x in d) - s * d[j] ** 2
        f = Q(rim * d[j] ** 2, 2 * (k * n) ** 2)
        # 1/sqrt(1-7/36) < 1.115
        assert Q(1115, 1000) ** 2 > Q(36, 29)
        lower = 1 - f * Q(2115, 1000) ** 2
        assert lower > Q(1, 2)
        m = len(d)
        B = [Q(0), Q(0)]
        E = [Q(int(i == j)) for i in range(m)]
        first = []
        exterior = []
        K = (na, nb)
        for tick in range(17):
            turns = [
                sum(
                    e * ((left == i) - (r == i))
                    for e, left, r in zip(E, p["left"][:m], p["right"][:m], strict=True)
                )
                for i in (0, 1)
            ]
            # Exterior electric difference is zero beyond the rim.
            for v in set(p["right"][:m]) - {1}:
                assert sum(E[i] for i in range(m) if p["right"][i] == v) == 0
            newB = [B[i] - 2 * turns[i] / K[i] for i in (0, 1)]

            def outside(Y):
                return sum(v * v for i, v in enumerate(Y) if p["right"][i] > 1) / 2

            inner = (
                sum(v * v for v in E)
                - outside(E)
                + sum(K[i] * B[i] * newB[i] / 6 for i in (0, 1))
            )
            assert inner + outside(E) == 1 and inner >= lower
            exterior.append(outside(E))
            flow = Q(0)
            for i in range(m):
                left, r = p["left"][i], p["right"][i]
                nextB = newB[r] if r == 1 else 0
                old = E[i]
                E[i] += (newB[left] - nextB) / 3
                if r > 1:
                    flow += (old + E[i]) * newB[left] / 6
            assert outside(E) - exterior[-1] == flow
            if tick < 3:
                first.append(str(flow))
            B = newB
        assert exterior[1] == f * Q(7, 9) ** 2
        result.append(
            dict(
                faces=[a, b],
                shared=s,
                rim=rim,
                ratio=str(f),
                first=first,
                lower=str(lower),
            )
        )
    return result
