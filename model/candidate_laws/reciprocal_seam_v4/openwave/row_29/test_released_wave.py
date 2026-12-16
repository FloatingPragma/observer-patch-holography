"""Check the source, straight receiver strip, held replies and precision."""

from collections import defaultdict
from fractions import Fraction as F
import json

from flint import arb, ctx

from ..row_26 import free_return as fr
from ..row_27 import return_pilot as pilot
from . import released_wave as rw


def test_real_releases_make_the_same_seed():
    g, _ = rw.region()
    e, b = rw.replay(g)[0]
    for t, dart, sign in (
        (-1, pilot.DARTS[0], 1),
        (0, pilot.DARTS[1], -1),
        (0, pilot.DARTS[1], 1),
        (0, pilot.DARTS[1], 0),
        (1, pilot.DARTS[0], 0),
    ):
        panel, initial = fr.launch(t, [(*dart, sign)])
        chart = panel.chart
        labels = {
            panel.faces["homes"][x]: y
            for x, y in zip(fr.pw.ORDER, fr.TYPES, strict=True)
        }
        untouched = labels.copy()
        active = parked = initial
        for order in (1, -1):
            parked = fr.balance.step(chart, parked)
            active = fr.balance.step(chart, active)
            for d in panel.pairs:
                assert fr.release(panel, d, active[0], labels) == order * rw.JUMPS[d]
            fr.check_charges(active[0], labels)
        assert labels == untouched
        assert all(active[0][d] - parked[0][d] == e[d] for d in set(active[0]) | set(e))
        for i, bd in enumerate(chart.boundary):
            j = g.index.get(bd[0]) if bd else None
            assert 3 * chart.area[i] * (active[1][i] - parked[1][i]) == (
                b[j] if j is not None else 0
            )


def test_straight_strip_and_delayed_null():
    g, distance = rw.region()
    trace = rw.replay(g)
    erased = rw.replay(g, 0)
    assert rw.report() == json.loads(rw.OUT.read_text())
    assert list(map(len, (g.area, distance))) == [52, 52]
    before = next(iter(rw.JUMPS))
    for n, edge in enumerate(rw.TAPS[:4]):
        i = g.index[edge]
        assert distance[i] == n and g.area[i] == 1
        path = dict(g.boundary[i])
        assert len(path) == len(g.boundary[i]) == 6
        d = edge
        for _ in range(3):
            d = (d[1], path[d[1]])
        assert d == before[::-1]
        if n:
            incoming = [trace[n - 1][0][e] for e in g.boundary[i] if e != d]
            assert incoming == [0] * 5 and trace[n - 1][0][d] == -F(4, 9**n)
        before = edge
        for history in (trace, erased):
            assert all(e[edge] == b[i] == 0 for e, b in history[:n])
            assert history[n][0][edge] == F(4, 9 ** (n + 1))
            assert history[n][1][i] == F(12, 9 ** (n + 1))
    assert distance[g.index[rw.DARK]] == 2
    dark = g.boundary[g.index[rw.DARK]]
    assert sorted(trace[1][0][d] for d in dark) == [-F(4, 81), 0, 0, 0, 0, F(4, 81)]
    assert [e[rw.DARK] for e, _ in trace] == [0, 0, 0, -F(56, 32805)]
    for e, b in trace:
        div = defaultdict(F)
        for (a, x), value in e.items():
            div[a] += value
            assert value == -e[x, a]
        assert not any(div.values()) and sum(b) == 0


def test_powers_from_chart_and_launch():
    # Apply the electric operator Cᵀ A⁻¹ C independently of the time recurrence.
    g, _ = rw.region()
    e = rw.replay(g)[0][0]
    x = e[rw.START]
    for tap, powers in (
        (rw.NEAR, (0, -1, -13, -F(253, 2))),
        (rw.NEXT, (0, 0, 1, F(103, 6))),
        (rw.FAR, (0, 0, 0, -1)),
    ):
        z = e.copy()
        for target in powers:
            assert z[tap] / x == target
            f = defaultdict(F)
            for bd, weight in zip(g.boundary, g.area, strict=True):
                value = sum(z[r] for r in bd) / weight
                for i, j in bd:
                    f[i, j] += value
                    f[j, i] -= value
            z = f


def test_inverse_and_held_checks():
    g, _ = rw.region()
    recorded = rw.replay(g)
    control = rw.replay(g, 0)
    x, *near = rw.inputs(g, recorded)
    v = F(1, 3)
    assert rw.decode(x, *near) == (v * v, 2, -1, v, v)
    assert rw.decode(*rw.inputs(g, control)) == (v * v, 1, 0, v, v)
    assert rw.decode(7 * x, *(7 * y for y in near)) == (v * v, 2, -1, v, v)
    assert recorded[3][0][rw.NEXT] == F(442, 19683)
    assert control[3][0][rw.NEXT] == F(118, 19683)
    assert recorded[3][1][g.index[rw.NEXT]] == F(346, 6561)
    with ctx.workprec(128):

        def ball(q):
            return arb(q.numerator) / q.denominator + arb(0, "1e-6")

        k, a, c, u, vv = rw.decode(*(ball(y) for y in (x, *near)))
        assert abs(k - arb(1) / 9) < 0.000003
        assert abs(a - 2) < 0.0001
        assert abs(c + 1) < 0.0012
        assert abs(u - arb(1) / 3) < 0.00002
        assert abs(vv - arb(1) / 3) < 0.00001
        next_e = ball(x) * (3 * a * k**2 - 103 * k**3 / 6)
        far = ball(x) * k**3
        next_b = (next_e + far - ball(x) * k**2) / vv
        assert abs(next_e - arb(442) / 19683) < 0.000004
        assert abs(far - arb(4) / 6561) < 5e-8
        assert abs(next_b - arb(346) / 6561) < 0.00002
