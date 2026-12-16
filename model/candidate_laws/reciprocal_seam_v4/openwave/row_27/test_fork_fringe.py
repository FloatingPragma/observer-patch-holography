"""Independent generator replay, timing floor and two-arrival controls."""

import json

import numpy as np
from scipy.linalg import expm

from . import fork_fringe as f
from ..row_23 import neutral_stress as stress


def test_shared_branch():
    saved = json.loads(f.OUT.read_text())
    rows = saved["readings"]
    guide = f.t.cp.guide
    s, _, x, loc = guide.open_guide(guide.registration()["1235"], [3, 2], [1, 0])
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    # Uniform coherent sum of all 35 backgrounds at each visitor position.
    basis = (loc == 1) / np.sqrt(35)
    reduced = [basis.T @ gate @ basis for gate in gates]
    for gate, small in zip(gates, reduced, strict=True):
        np.testing.assert_allclose(gate @ basis, basis @ small, atol=2e-14, rtol=0)
    # Exact generating functions of all future appointments on this subspace.
    cycle = reduced[1] @ reduced[0] @ reduced[2]
    reach = reduced[1] @ (reduced[0] @ reduced[2] @ reduced[1] @ reduced[0])
    starts = np.stack([np.eye(8)[1], reach[:, 4]], axis=1)
    outputs = np.stack([reduced[2][0], (reduced[0] @ reduced[2])[7]])
    for z in [0, 0.7j, -0.9, 0.9 * np.exp(1.35j)]:
        m = outputs @ np.linalg.solve(np.eye(8) - z * cycle, starts)
        assert abs(np.linalg.det(m)) < 1e-13
        assert abs(m).min() > 1e-3

    # Independent replay with the actual three-colour phase on all histories.
    ray = np.linalg.eigh(f.t.charts.booked_generators()[0, :3, :3])[1][:, -1]
    rho = f.sources()
    initial = np.column_stack([x, basis[:, 6]])
    for key, row in rows.items():
        start, first, last = row["stops"]
        home, end = (loc[:, f.LABELS.index(i)] == 1 for i in key)
        y = initial
        for n in range(first):
            if n == start:
                y = y * home[:, None]
            if n >= start:
                assert np.max(abs(y[end])) < 1e-13
            y = gates[n % 3] @ y
        after = np.eye(len(loc))
        for n in range(first, last):
            after = gates[n % 3] @ after
        colours = np.tile(ray, (len(loc), 1))
        colours[end] = f.t.turn(1) @ ray
        final = after[end] @ (y[:, :, None] * colours[:, None, :]).reshape(len(y), -1)
        out = final.reshape(len(final), 21, 3)
        rates = np.einsum("kij,aic,ajc->k", rho, out, out.conj())
        np.testing.assert_allclose(rates, row["turns"][1], atol=3e-14, rtol=0)


def test_discrimination():
    receipt = f.report()
    saved = json.loads(f.OUT.read_text())
    gap = receipt["mismatch"]
    np.testing.assert_allclose(gap, saved["mismatch"], atol=2e-12, rtol=0)
    assert min(gap[:-1]) > 0.0146 and abs(gap[-1]) < 1e-12
    assert gap[-2] - gap[-3] > 0.001
    assert max(receipt["coherence_squared"]["21"][:-1]) < 0.35
    for p in (0, 1):
        for block in stress.frame(p):
            assert not block[:, 0, 19].any()
    for key, d in receipt["readings"].items():
        for field, value in d.items():
            np.testing.assert_allclose(
                value, saved["readings"][key][field], atol=3e-13, rtol=0
            )
        for name in ("early", "ready", "hit_hit"):
            assert abs(d[name][-3] - d[name][-2]) < 1e-14
        assert min(d["hit_hit"]) > 0.00024 and max(abs(f.ratio(d))) < 2.4
        if key[0] == "2":
            assert min(d["early"]) > 0.02
        retention = np.sqrt(np.array(d["hit_hit"]) / d["early"])
        np.testing.assert_allclose(retention, 0.70711, atol=1e-5, rtol=0)
        a, b, c, e = np.array(d["turns"])
        np.testing.assert_allclose(a + c, b + e, atol=1e-14, rtol=0)


def test_incident_mixture():
    # Different incoming memories and unknown leaf phases still cancel.
    def norm(v):
        return np.vdot(v, v).real

    data = {}
    for end, hold, ratio in (("1", 0.6j, 0.25), ("Y", 0.4 - 0.2j, -0.6j)):
        for sender, delay in (("2", 0.2j), ("5", -0.4 + 0.2j)):
            first = np.array([0.15, 0])
            later = (delay + ratio) * first + [0, 0.25]
            a = hold * first
            b = later - a
            assert abs(np.vdot(a, b)) ** 2 < 0.5 * norm(a) * norm(b)
            data[sender + end] = dict(
                early=norm(first),
                hit_hit=norm(a),
                turns=[
                    0.6 * norm(a + b) + 0.4 * norm(1j**k * a + b) for k in f.t.QUARTERS
                ],
            )
    assert abs(f.compare(data)) < 1e-13
