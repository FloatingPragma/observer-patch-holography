"""Reconstruct the Q, BK and R records and a 72-dimensional ordered comparison from the exterior."""

import argparse
import json
from fractions import Fraction as F

import sympy as sy
from flint import nmod_mat

from ...openwave.row_26 import q_conserved as qc
from ...openwave.row_26 import q_weights as qw
from .rail_motion import read
from .rail_response import (
    BASE,
    HERE,
    HORIZON,
    PRIME,
    Cut,
    collect,
    coordinates,
    decode,
    digest,
    encode,
    ordered,
    qa,
    qr,
    serial,
)

TAPS = "PQRW"
EXTRA = (1597177433, 1597177766)
ACTIVE = (*BASE, 10, 11, 12, 13)


def layout(c, p):
    g = p.chart
    taps = [tuple(p.reg["panels"][k]["tap"]) for k in "PQ"] + [qc.R, EXTRA]
    assert len(set(sum(taps, ()))) == 8 and not set(sum(taps, ())) & set(c.homes)
    assert not {tuple(sorted(d)) for d in taps} & set(c.read_edges)
    edges = c.edges + taps
    seeds = []
    for i in range(17):
        face = c.graph.boundary[i]
        j = g.index[face[0]]
        assert set(g.boundary[j]) == set(face)
        seeds.append(j)
    direct = {g.index[d] for e in edges for d in (e, e[::-1])}
    assert direct <= set(seeds)
    region = direct.copy()
    sizes = [len(region)]
    for _ in range(3):
        region |= {g.index[b, a] for i in region for a, b in g.boundary[i]}
        sizes.append(len(region))
    assert sizes == [10, 26, 54, 105] and set(seeds) <= region
    order = seeds + sorted(region - set(seeds))
    C = sy.zeros(len(order), 14)
    V = sy.zeros(len(order))
    for row, i in enumerate(order):
        V[row, row] = 2
        for a, b in g.boundary[i]:
            w = sy.Rational(1, 9 * g.area[i])
            V[row, row] -= w
            j = g.index.get((b, a))
            if j in region:
                V[row, order.index(j)] += w
            for d, sign in [((a, b), 1), ((b, a), -1)]:
                if d in edges:
                    C[row, edges.index(d)] += sign
    P = sy.diag(coordinates(c), sy.eye(4))
    assert C[:, list(ACTIVE)] * P == C and C.rank() == 9
    return edges, sizes, C, sy.SparseMatrix(V), P


def corrected(c, left, right, grid=None):
    """A magnetic kick may reach the belt. Use sums of successive magnetic readings."""
    a, b = c.surface(left[:3], grid), c.surface(right[:3], grid)
    out = {}
    for key in c.views:
        y = (a[key] - b[key]) / (2 * qa.PHASE)
        # The inversion expects the first two profiles. The free second-order
        # recurrence for a kick is for the cumulative magnetic profile.
        y[18:36, :] += y[:18, :]
        y[45:, :] += y[36:45, :]
        out[key] = y
    return out


def forward(c, C, V, P, packets):
    ans = {}
    for name, view in c.views.items():
        initial = sy.Matrix.hstack(*[-view.invert(q) for q in packets[name]])
        u = (c.mass.inv() * initial).col_join(sy.zeros(C.rows - 17, len(ACTIVE)))
        prev = sy.zeros(*u.shape)
        signal = [sy.zeros(14, 14)]
        for _ in range(HORIZON):
            signal.append(C.T * u * P)
            prev, u = u, V * u - prev
        assert all(S.is_symmetric() for S in signal)
        ans[name] = signal
    assert ans["left"] == ans["right"]
    return ans["left"]


def measurements(c, g, initial, edges):
    packets = {name: [] for name in c.views}
    direct = []
    for k, e in enumerate(edges):
        a, b = [collect(c, g, initial, s, e, HORIZON) for s in (-1, 1)]
        response = sy.Matrix(
            [
                [(m[d] - n[d]) / (2 * qa.PHASE) for d in edges]
                for (m, _), (n, _) in zip(a, b, strict=True)
            ]
        )
        direct.append(response)
        if k in ACTIVE:
            exact = corrected(c, a, b)
            grid = corrected(c, a, b, 10**6)
            for name, v in c.views.items():
                y = exact[name]
                estimate = v.reader * grid[name]
                assert max(map(abs, (estimate - v.invert(y)))) < F(1, 2)
                packets[name].append(y)
    return packets, direct


def closure_shift(c, C, a, b):
    """Use differences of two exterior records on the same common background."""
    p, q = c.surface(a[:3]), c.surface(b[:3])
    live = C[:17, [1, 3]]
    rows = list(live.T.rref()[1])
    shift = {}
    for key, view in c.views.items():
        m = view.invert(p[key] - q[key])
        z = live[rows, :].inv() * m[rows, :]
        if live * z != m:
            raise ValueError("Not an AB and CD difference on the same reference")
        shift[key] = z
    assert shift["left"] == shift["right"]
    return shift["left"]


def drift(lags, z):
    """The fixed opening difference is electric on AB and CD. The accumulated impulse predicts all later readings."""
    v = sy.zeros(14, 1)
    v[1], v[3] = z
    out = [v]
    for R in lags[1:]:
        out.append(out[-1] - R * v / 54)
    return sy.Matrix.hstack(*out).T


def closures(c, h, p, panel, ids, edges, C, lags):
    g = p.chart
    # Evaluate observed differences directly. A common launch loop cancels
    # before the update, so no truncation of its far return is required.
    tests = {}
    for label in qw.LOOPS:
        cases = qw.fields(g, h, panel, ids, label)
        runs = [qc.history(g, z, 2) for z in cases]
        trial = []
        for tag, z, r in zip(qr.NAMES, cases, runs, strict=True):
            inferred = closure_shift(c, C, r, runs[0])
            prediction = drift(lags, inferred)
            assert all(
                z[d] - cases[0][d] == prediction[0, i] for i, d in enumerate(edges)
            )
            changes = [
                (d, z[d] - cases[0][d])
                for d in set(z) | set(cases[0])
                if z[d] != cases[0][d]
            ]
            assert all(
                d in [edges[1], edges[3], edges[1][::-1], edges[3][::-1]]
                for d, _ in changes
            )
            assert all(
                r[t][0][d] - runs[0][t][0][d] == prediction[t, j]
                for j, d in enumerate(edges)
                for t in range(3)
            )
            trial.append(
                {
                    "word": tag,
                    "AB_CD": serial(inferred),
                    "Q1_BK1_R2_relative_to_AD": serial(
                        [prediction[1, 11], prediction[1, 7], prediction[2, 12]]
                    ),
                }
            )
        if label == "DE":
            base = cases[0]
            # Only differences are supported on the guide throughout this test.
            # The seven-step central read is exact inside three complete layers.
            for record, field in zip(trial, cases, strict=True):
                e = field.copy()
                for d in set(base) | set(e):
                    e[d] -= base[d]
                state = e, [F()] * len(g.area)
                actual = []
                for _ in range(HORIZON + 1):
                    actual.append([state[0][d] for d in edges])
                    state = qr.fb.step(g, state)
                expected = drift(lags, sy.Matrix([F(x) for x in record["AB_CD"]]))
                assert expected == sy.Matrix(actual)
        assert len({tuple(t["Q1_BK1_R2_relative_to_AD"][:2]) for t in trial}) == 4
        tests[label] = trial
    assert all(v == tests["DE"] for v in tests.values())
    return {
        "backgrounds": list(tests),
        "observations": tests["DE"],
        "additional_copies_are_common_background_checks": True,
    }


def make(mount=False):
    c = Cut(mount)
    p, h, panel, ix = qr.apparatus()
    assert c.meta["manifest_sha256"] == p.faces["runs"]["level202-r3000"]
    edges, sizes, C, V, P = layout(c, p)
    old = read("rail_response")
    c.meta["inputs"].update(
        {f.name: digest(f) for f in (HERE / "rail_response.json", qc.OUT, qw.OUT)}
    )
    packets, data = measurements(c, p.chart, qr.sharp(h, panel, ix[0], False), edges)
    R = forward(c, C, V, P, packets)
    for j, z in enumerate(data):
        assert z == sy.Matrix.vstack(*[M[j, :] for M in R])
    assert all(
        z[:10, :10] == decode(m) for z, m in zip(R, old["commutators"], strict=True)
    )
    K = ordered(R, ACTIVE)
    reduced = nmod_mat(
        [
            [int(x.p) * pow(int(x.q), -1, PRIME) % PRIME for x in row]
            for row in K.tolist()
        ],
        PRIME,
    )
    residue = int(reduced.det())
    assert residue and K.T == -K and K.rows == 72
    comparisons = closures(c, h, p, panel, ix, edges, C, R)
    return {
        "scope": "2a. The Q follow-up with common background, paired phase settings, known incidence and sharp preparation differences. All dates are field visits.",
        "source": c.meta,
        "instruments": old["links"] + list(TAPS),
        "ordered_edges": edges,
        "active": ACTIVE,
        "face_counts": sizes,
        "static_projection": encode(P),
        "exterior": {key: [serial(v) for v in col] for key, col in packets.items()},
        "responses": [encode(M) for M in R],
        "entries": 14 * 14 * HORIZON,
        "held_receiver_entries": 14 * 14 * (HORIZON - 2),
        "ordered_variables": K.rows,
        "modulus": PRIME,
        "determinant_residue": residue,
        "closure_comparison": comparisons,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
