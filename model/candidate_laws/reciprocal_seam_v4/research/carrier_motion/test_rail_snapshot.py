"""A joint field visit. Verify every column using the weighted incidence recurrence."""

import json

import sympy as sy

from . import rail_snapshot as s

m = s.m


def test_full_replay():
    r = json.loads(json.dumps(s.make()))
    assert r == m.read("rail_snapshot")
    assert {t["label"] for t in r["all_placements"]} == {m.labels(a) for a in m.PAIRS}


def test_face_propagation():
    _, g, edges, path, _ = m.settings()
    record = m.read("rail_snapshot")
    arms = s.arrays(g, edges)
    n = len(g.area)
    W = sy.MutableSparseMatrix(2 * sy.eye(n))
    c = sy.MutableSparseMatrix(n, 9, {})
    for i, bd in enumerate(g.boundary):
        for a, b in bd:
            w = sy.Rational(1, 9 * g.area[i])
            W[i, i] -= w
            t = g.index.get((b, a))
            if t is not None:
                W[i, t] += w
    for j, i in enumerate(m.ACTIVE):
        e = edges[i]
        c[g.index[e], j] += 1
        c[g.index[e[::-1]], j] -= 1
    V = sy.SparseMatrix.diag(*(sy.Rational(6, t) for t in g.area)) * c
    old = sy.SparseMatrix.zeros(n, 9)
    seq = [old]
    for _ in range(11):
        seq.append(V)
        old, V = V, W * V - old
    for b, arm in enumerate(arms):
        A = m.decode(record["arms"][str(b)]["matrix"])
        R = [
            sy.Matrix.vstack(*(q[g.index[d], :] - q[g.index[d[::-1]], :] for d in arm))
            for q in seq
        ]
        assert s.matrix(R) == A
        U = A.inv(method="DM")
        assert U[27:, :] * A[:, :27] == sy.zeros(9, 27)
        assert U[27:, :] * A[:, 27:] == sy.eye(9)
        assert s.gain(U[27:, :]) < 14404
        for example in record["all_placements"]:
            y = sy.Matrix(
                [sy.Rational(z) for z in example["readings"][36 * b : 36 * b + 36]]
            )
            assert m.labels(s.locate(U, y, m.codes(path))) == example["label"]


def test_twenty_settings_from_one_common_visit():
    """Replace every time-separated marginal by a form on one simultaneous array."""
    import numpy as np

    from . import rail_marginals as a

    r = m.read("rail_snapshot")
    C = m.decode(r["charge_coordinates"])
    Y = a.pilot(C)
    probability = np.array(m.read("rail_masked")["release"]["common_distribution"])
    probability /= probability.sum(axis=0)
    _, K = m.rt.prior()
    K.extend(
        m.decode(m.read("rail_trains")["returns"][str(n)]["table"]) for n in (12, 13)
    )
    F = sy.zeros(8, 9)
    settings = []
    for n, q in enumerate(m.read("rail_masked")["outer_calibration"], 1):
        F += K[n][10:, list(m.ACTIVE)].col_join(m.decode(q)) / 54
        if n >= 9:
            settings.append(F)
    W = sy.Matrix.vstack(*settings)
    ordered = {row["label"]: row["readings"] for row in r["all_placements"]}
    for j in (0, 1):
        A = m.decode(r["arms"][str(j)]["matrix"])
        V = A.inv(method="DM")[27:, :]
        data = m.decode([ordered[m.labels(q)][36 * j : 36 * j + 36] for q in m.PAIRS]).T
        projected = V * data
        # All recorded pulses differ by placement. These columns enter as one
        # visit per array, with no use of the earlier per-placement readings.
        assert W * projected == Y
        ix = [8 * t + 4 * j + i for t in range(5) for i in range(4)]
        scale, M = a.design(Y[ix, :])
        ref, mixed = a.instruments(W[ix, :] * projected, probability)
        p = a.recover(M, a.deconvolve(ref, mixed, scale))
        np.testing.assert_allclose(p, probability, atol=1e-9, rtol=0)
