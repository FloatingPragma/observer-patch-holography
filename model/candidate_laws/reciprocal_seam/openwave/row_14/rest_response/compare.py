"""Translate the nine, return all stocks and compare the work left in the field."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import swap_term
from . import joint
from ..separated_clock import compare as c

HERE = Path(__file__).resolve().parent
EXAMPLE = c.PATH[::-1] + (5,)
PRIMARY = (12, 16, 0, 3, 1, 25, 66, 67, 65, 26, 60)


def scale(x):
    return int((x * 10**9) // 1)


def chart(f):
    C = sp.Matrix(f.c.astype(int))
    A = sp.diag(*[sp.Rational(6, round(6 * t)) for t in f.area])
    assert C.rank() == 26 and C * sp.ones(27, 1) == sp.zeros(105, 1)
    return C, A


def schedule(C, A):
    """Positive probabilities for independent integer waits. No mode fitting."""
    z = sp.Symbol("z")
    face = sp.eye(27) - A * C.T * C / 18
    chi, rem = sp.div(face.charpoly(z).as_expr(), z - 1)
    assert rem == 0
    ann = sp.Poly(sp.cancel((2 * z) ** 26 * chi.subs(z, (z + 1 / z) / 2)), z)
    coeff = [int(t) for t in ann.clear_denoms()[1].all_coeffs()]
    assert len(coeff) == 53 and coeff == coeff[::-1]
    for k in range(68):
        if min(coeff) > 0:
            break
        coeff = [a + b for a, b in zip([0] + coeff, coeff + [0])]
    assert min(coeff) > 0 and k == 67 and len(coeff) == 120
    assert sp.rem(sp.Poly.from_list(coeff + [0], z), ann).is_zero
    return coeff


def numerator(m):
    d = lcm(*(int(x.q) for x in m))
    return np.array((m * d).tolist(), dtype=object), d


def kernels(f, m, C, A):
    """Transverse Gram matrices on booked electric pulses 0 to 9 steps apart."""
    D = sp.zeros(80, len(f.edges))
    for i, (u, v) in enumerate(f.edges):
        D[u, i], D[v, i] = 1, -1
    assert D * C == sp.zeros(80, 27)
    P = sp.eye(105) - D.T * sp.Matrix(m.exact.tolist()) * D / m.den
    assert P * P == P and P * C == C
    Y = sp.eye(105) - C * A * C.T / 18
    K = [P, P + Y - sp.eye(105)]
    for _ in range(2, 10):
        K.append(2 * Y * K[-1] - K[-2])
    den = lcm(*(int(x.q) for row in K for x in row))
    return np.array(
        [[[int(u) for u in v] for v in (x * den).tolist()] for x in K], dtype=object
    ), den


def inventory(duty, matter):
    w = c.weight(duty)
    q = c.records(matter).astype(object)[:, :10]
    for i in range(10):
        for k, key in enumerate(c.KEYS):
            label = c.word(key, matter)[i]
            u = swap_term(label, 0)
            assert (u.left, u.right, u.flux) == (0, label, -q[k, i])
    M = sp.Matrix(((q.T * np.array([w[k] for k in c.KEYS])) @ q / 18).tolist())
    assert M == M[::-1, ::-1] and M.trace() == sp.Rational(24 - 9 * matter, 18)
    v, d = numerator(M)
    return np.vectorize(int, otypes=[object])(v), d


def paths(g, f):
    paths = np.array(
        [
            (*p, k)
            for a in c.paths(g)
            for p in (a, a[::-1])
            for k in sorted(g[p[-1]])
            if k not in p
        ]
    )
    assert len(paths) == len(set(map(tuple, paths))) == 20128
    d = nx.floyd_warshall_numpy(g, nodelist=range(80))
    assert (d[paths].min(axis=1).max(axis=1) >= 4).all()

    def intact(x):
        return np.logical_and.reduce(
            [
                (d[x[:, i, None], x] == abs(i - np.arange(10))).all(axis=1)
                for i in (4, 5)
            ]
        )

    stable = intact(paths[:, :10]) & intact(paths[:, 1:])
    edge = np.full((80, 80), -1, dtype=int)
    sign = np.zeros((80, 80), dtype=int)
    for i, (a, b) in enumerate(f.edges):
        edge[a, b] = edge[b, a] = i
        sign[a, b], sign[b, a] = 1, -1
    x, y = paths[:, :10], paths[:, 1:]
    assert np.all(edge[x, y] >= 0)
    return paths, stable, edge[x, y], sign[x, y]


def prices(K, edges, sign, M):
    """All prices are integer numerators in a shared denominator for this class."""
    data, d = K
    m, e = M
    turn = data[0, edges, edges] @ m.diagonal()
    fixed = turn.copy()
    grad = np.full(turn.shape, m.trace() * d, dtype=object) - turn
    for lag in range(1, 10):
        a = edges[:, :-lag]
        b = edges[:, lag:]
        factor = 2 * sign[:, :-lag] * sign[:, lag:] * np.diag(m, lag)
        fixed += (data[lag, a, b] * factor).sum(axis=1)
        grad -= (data[0, a, b] * factor).sum(axis=1)
    assert min(grad) > 0 and min(fixed) >= 0 and min(turn) >= 0
    return np.array([grad, 2 * turn, 2 * fixed]), d * e


def run(archive=None):
    c.r.quiet()
    g, m = c.input_sphere(archive)
    f, _ = c.launch.complete()
    C, A = chart(f)
    coeff = schedule(C, A)
    K = kernels(f, m, C, A)
    paths_all, stable, edges, sign = paths(g, f)
    cert = [joint.bounds(p) for p in (0, 1)]
    record = []
    for duty in [2, 1]:
        (N, a), (P, b) = [prices(K, edges, sign, inventory(duty, k)) for k in [0, 1]]
        delta = N * b - P * a

        def row(v):
            return dict(
                minimum=scale(F(min(v), a * b)),
                maximum=scale(F(max(v), a * b)),
                negative=int((v < 0).sum()),
                negative_preserving=int((v[stable] < 0).sum()),
                ties=int((v == 0).sum()),
            )

        def sample(path):
            i = int(np.flatnonzero((paths_all == path).all(axis=1))[0])
            assert stable[i]
            return dict(
                path=path,
                gradient_gap=scale(F(delta[0, i], a * b)),
                trip_N=scale(F(N[1, i], a)),
                trip_P=scale(F(P[1, i], b)),
                trip_gap=scale(F(delta[1, i], a * b)),
                fixed_gap=scale(F(delta[2, i], a * b)),
            )

        def idle(j):
            n, p = c.table(m, j)
            x = sum((n[k] - p[k]) * w for k, w in c.weight(duty).items()) / (18 * m.den)
            return dict(
                receiver=j,
                clearance=min(nx.shortest_path_length(g, i, j) for i in EXAMPLE),
                gap=scale(x),
            )

        record.append(
            dict(
                duty_x2=duty,
                rank_slide_floors_x1e9=joint.scores(duty, cert),
                gradient=row(delta[0]),
                trip=row(delta[1]),
                fixed_legs=row(delta[2]),
                original=sample(EXAMPLE),
                contrast=sample(PRIMARY),
                original_idle=[idle(j) for j in (78, 12, 67)],
            )
        )
    return dict(
        manifest_sha256=c.sphere.MANIFESTS["level1"],
        index_sha256=c.launch.PIN,
        units="floor of N minus P or named work times 1e9",
        directed_paths=len(stable),
        preserving=int(stable.sum()),
        rank_slide_count_budget=cert,
        waits=[1, len(coeff)],
        weight_sum=str(sum(coeff)),
        coefficients_sha256=sha256(json.dumps(coeff).encode()).hexdigest(),
        comparisons=record,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("All translations, both preparations and cadence controls checked.")
