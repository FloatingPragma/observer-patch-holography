"""Check the local first energy balance and an alternative incoming preparation."""

import json
from fractions import Fraction as F

import numpy as np
from scipy.linalg import expm

from . import q_profile as q


def test_profile_and_magnetic_replay():
    table = json.loads(q.OUT.read_text())
    assert table == json.loads(json.dumps(q.report()))
    p, h, s, order = q.run.setup()
    g = p.chart
    totals = []
    for k, j in enumerate(order):
        e = q.run.launch(h, s, j)
        ee, b = q.run.bs.pw.iw.wave.advance(g, e, [F()] * len(g.area))
        for name, row in table["edges"].items():
            edge = tuple(q.BASE + int(x) for x in name.split("/"))
            i, r = g.index[edge], g.index[edge[::-1]]
            mean = (e[edge] + ee[edge]) / 2
            flow = mean * (b[i] / g.area[i] + b[r] / g.area[r]) / 3
            assert row[2][k] == 18 * e[edge] and row[3][k] == 18 * ee[edge]
            assert row[4][k] == 648 * flow
        entries = []
        for i, bd in enumerate(g.boundary):
            x = b[i] / (3 * g.area[i])
            # Positive squares form, independent of the ledger's mixed term.
            val = (
                sum((ee[d] - x) ** 2 for d in bd) / 2
                + (9 * g.area[i] - F(len(bd), 2)) * x * x
            )
            if val:
                row = table["faces"][q.dart(min(bd))]
                assert row[1][k] == 3 * b[i] and row[6][k] == 648 * val
            entries.append(val)
        assert sum(entries) == 16 and min(entries) >= 0
        totals.append(entries)
    signed = [81 * q.run.slope(t) for t in zip(*totals, strict=True)]
    assert sum(max(0, v) for v in signed) == 66
    assert sum(min(0, v) for v in signed) == -66
    assert [sum(row[-1][i] for row in table["faces"].values()) for i in range(4)] == [
        -96,
        72,
        24,
        0,
    ]
    gate = tuple(p.reg["panels"]["Q"]["tap"])
    sending = g.index[gate]
    flow = []
    for d in g.boundary[sending]:
        row = table["edges"][q.dart(min(d, d[::-1]))]
        flow.append(row[-1] if d < d[::-1] else -row[-1])
    assert sorted(flow) == [-34] * 2 + [2] * 8
    assert sum(row[-1] != 0 for row in table["edges"].values()) == 10


def test_radial_bounds_and_independent_background():
    table = json.loads(q.OUT.read_text())
    assert table["radial"]["Q"]["shells"] == [4, 56, -60]
    assert table["radial"]["BK"]["shells"] == [-32, 20, 12]
    assert table["radial"]["KB"]["shells"] == [-34, 22, 12]
    for row in table["radial"].values():
        cumulative = [sum(row["shells"][:j]) for j in range(4)]
        assert row["bounds"] == [min(cumulative), max(cumulative)]
    p, h, s, order = q.run.setup()
    g = p.chart
    shifted = []
    for j in order:
        e = q.run.launch(h, s, j)
        q.fb.add(e, (h["D"], h["E"]), 1)
        q.fb.add(e, (h["D"], h["L"]), -1)
        shifted.append(q.fb.step(g, (e, [F()] * len(g.area))))
    gate = tuple(p.reg["panels"]["Q"]["tap"])
    assert shifted[0][0][gate] == F(-1, 18)
    for i, bd in enumerate(g.boundary):
        y = q.run.slope([q.fb.density(g, i, v) for v in shifted])
        row = table["faces"].get(q.dart(min(bd)))
        assert 81 * y == (row[-1][-1] if row else 0)


def test_same_q1_can_reverse_ring():
    table = json.loads(q.OUT.read_text())
    assert table["Q_ring_times_162"] == [447, 807, 695, 815]
    assert table["Q_ring_balanced"] == 60 and table["Q_ring_reweighted"] == -32
    p, h, s, order = q.run.setup()
    # Prepare the inverse images, then propagate normally. No choice at handoff.
    u = expm(-1j * s._generator(s.layers[1])) @ expm(-1j * s._generator(s.layers[0]))
    gate = tuple(p.reg["panels"]["Q"]["tap"])
    q1 = []
    for j in order:
        stop = q.fb.step(p.chart, (q.run.launch(h, s, j), [F()] * len(p.chart.area)))
        q1.append(stop[0][gate])
    assert q1 == [0, F(2, 9), F(-2, 9), 0]
    result = []
    for probability in (0.25, 0.5, 0.75):
        wanted = [0.25, probability / 2, probability / 2, 0.75 - probability]
        target = np.zeros(6)
        target[order] = np.sqrt(wanted)
        launch = u.conj().T @ target
        assert np.isclose(np.vdot(launch, launch), 1, rtol=0, atol=1e-13)
        rates = abs(s.evolve(2, launch)[order]) ** 2
        np.testing.assert_allclose(rates, wanted, rtol=0, atol=1e-13)
        assert abs(rates[0] + rates[3] - (1 - probability)) < 1e-13
        result.append(rates @ table["Q_ring_times_162"])
    assert abs(result[2] - result[0] + 32) < 1e-10
