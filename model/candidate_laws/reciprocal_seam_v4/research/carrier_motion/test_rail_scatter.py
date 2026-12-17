"""Check each signed pulse from the face walk and stress the analytic loss bound."""

import json
from fractions import Fraction as F

import mpmath as mp
import sympy as sy

from . import rail_scatter as s


def test_times_symmetry_and_contrasts():
    data = json.loads(json.dumps(s.make()))
    assert data == s.read("rail_scatter")
    ray = data["EF"]
    assert ray["direct"]["first"] == [
        [0, 2, 3, 3, 1],
        [2, 0, 4, 4, 2],
        [3, 4, 0, 1, 3],
        [3, 4, 1, 0, 4],
        [1, 2, 3, 4, 0],
    ]
    assert len(ray["echoes"]) == 16
    for r in ray["echoes"]:
        assert r["first_echo"] - r["launch_after"] == r["send"] + r["receive"]
        if r["send"] == r["receive"]:
            assert r["first_echo"] + r["launch_after"] == 8
    assert (
        len({tuple(r["equal_incident"]["integrated_loss"]) for r in ray["echoes"]}) == 1
    )
    R = data["equal_onsets"]
    assert len({tuple(x[:2]) for x in R["self"]}) == 4
    assert len({x[2] for x in R["self"]}) == 7
    assert all(
        F(x["equal_incident"]["per_mean_strict_error"]) > F(57, 10**9)
        for x in data["launch_at_release"].values()
    )


def test_independent_face_walk():
    c, g, edges, *_ = s.live.inputs()
    stations = tuple(dict.fromkeys((*s.PROBES.values(), *s.RAYS, *s.RING)))
    T = s.table(c, g, stations)
    # A response through four writes traverses at most three face adjacencies.
    # Root faces plus three layers include every end. Verify this on the cut.
    near = {g.index[e] for d in edges for e in [d, d[::-1]]}
    for _ in range(3):
        near.update([g.index[b, a] for i in near for a, b in g.boundary[i]])
    for d in stations:
        assert {g.index[d], g.index[d[::-1]]} <= near
    links = tuple(c.edges) + stations
    n = len(g.area)
    B = sy.MutableSparseMatrix(n, len(links), {})
    W = sy.MutableSparseMatrix(2 * sy.eye(n))
    for j, d in enumerate(links):
        B[g.index[d], j] += 1
        B[g.index[d[::-1]], j] -= 1
    for i, bd in enumerate(g.boundary):
        for a, b in bd:
            k = sy.Rational(1, 9 * g.area[i])
            W[i, i] -= k
            if (b, a) in g.index:
                W[i, g.index[b, a]] += k
    old = sy.SparseMatrix.zeros(n, len(links))
    V = sy.SparseMatrix.diag(*(sy.Rational(6, h) for h in g.area)) * B
    for t in range(4):
        assert B.T * V == sy.Matrix([[T[a, b][t] for b in links] for a in links])
        old, V = V, W * V - old


def test_oscillatory_kernel_controls():
    # Numerical cross-check against the closed antiderivative. The proof covers unbounded x.
    with mp.workdps(56):
        g = mp.pi / 4

        def B(x):
            w = mp.sqrt(g * g + x * x)
            return (g / w) ** 2 * (mp.mpf("0.5") - mp.sin(2 * w) / (4 * w))

        def real(q):
            return mp.mpf(q.numerator) / q.denominator

        for tag, row in s.read("rail_live")["unprobed"].items():
            m = F(row["detuning_second_moment_upper"])
            a = F(row["entry_moving_probability"][0])
            for delta in [F(1, 2), F(5, 324 * 648)]:
                lo, hi = map(real, s.loss(row, delta))
                d = real(delta)
                for x in map(mp.mpf, [".01", ".4", "2", "5", "50", "10000"]):
                    p = min(real(a), real(m) / x**2)
                    y = p * (B(x) - (B(x - d) + B(x + d)) / 2) + (real(a) - p) * (
                        B(0) - B(d)
                    )
                    assert lo <= y <= hi, tag
