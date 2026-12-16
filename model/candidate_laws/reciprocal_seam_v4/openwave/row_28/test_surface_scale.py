"""Check a matched time comparison, including a conformal drift control."""

import json
from fractions import Fraction as F

import pytest
from flint import arb

from . import surface_scale as ss


def test_replay_and_stencil():
    record = json.loads(ss.OUT.read_text())
    assert record == json.loads(json.dumps(ss.report(), default=str))
    for row in record["launches"]:
        p, labels, e, pairs, bk = ss.bs.prepare(*row["launch"])
        labels[bk[0]] = 2
        g = p.chart
        centre = g.index[bk[::-1]]
        ids = [g.index[d[::-1]] for d in ss.RIM]
        assert [F(g.area[centre], g.area[i]) for i in ids] == list(
            map(F, row["relative_inverse_areas"])
        )
        assert [len(g.boundary[i]) for i in ids + [centre]] == [6, 6, 6, 10, 6, 10, 6]
        # The normalized-field update is independent of the raw integrated one.
        z = [F()] * len(g.area)
        ss.bs.launch(p, labels, e, z, pairs)
        for n, values in enumerate(row["electric"]):
            assert [e[d] for d in ss.RIM] == list(map(F, values))
            if n < 3:
                assert [
                    sum(e[d] for d in g.boundary[j]) for j in ids + [centre]
                ] == list(map(F, row["curls"][n]))
                e, z = ss.bs.fr.balance.step(g, (e, z))
        assert row["optical"] == ["1/9"] * 3
        for k in ("kinetic_ratios", "duration_ratios", "scale_squared_ratios"):
            assert row[k] == ["1"] * 2


def test_missing_third_link():
    e, x = ss.observe(0, 0)
    d = ss.differences(e)
    for rho in (F(99, 100), F(101, 100)):
        ratio = (160 - 81 * rho) / 79
        gamma = 9 * rho / 79 - F(2, 711)
        weights = [(v * ratio / gamma + x[0][-1]) / x[0][j] for j, v in enumerate(d[0])]
        assert min(weights) > 0 and gamma > 0 and ratio > 0
        predicted = [
            rho * v + gamma * (weights[j] * x[1][j] - x[1][-1])
            for j, v in enumerate(d[0])
        ]
        a, b, c = ss.TRAIN
        assert [predicted[a], predicted[b]] == [d[1][a], d[1][b]]
        assert abs(predicted[c] - d[1][c]) == F(3, 79)
        assert (ratio / rho**2 > 1) == (rho < 1)


@pytest.mark.parametrize(
    "duration,scale,gain", [(2, 2, 1), (2, 1, 1), (1, 2, 1), (2, 2, F(1, 2))]
)
def test_scalar_control(duration, scale, gain):
    # Replay two whole field updates. Only the second action is changed.
    p, labels, e, pairs, bk = ss.bs.prepare(0)
    labels[bk[0]] = 2
    g = p.chart
    b = [F()] * len(g.area)
    ss.bs.launch(p, labels, e, b, pairs)
    ids = [g.index[d[::-1]] for d in ss.RIM] + [g.index[bk[::-1]]]
    links, curls = [[e[d] for d in ss.RIM]], []
    for alpha, beta in ((1, 1), (duration * gain, F(duration) / (gain * scale**2))):
        sums = [sum(e[d] for d in boundary) for boundary in g.boundary]
        curls.append([sums[i] for i in ids])
        for i, bd in enumerate(g.boundary):
            b[i] -= alpha * sums[i] / 3
            for d in bd:
                ss.bs.fr.outside.add(e, d, beta * b[i] / (3 * g.area[i]))
        links.append([e[d] for d in ss.RIM])
    rho, r, _ = ss.first(links, curls)
    assert r / rho == duration * gain
    assert r / rho**2 == (scale * gain) ** 2
    assert links[2][4] - links[1][4] == -F(duration) / (gain * scale**2)
    if gain != 1:
        assert links == ss.observe(0, 0)[0][:3]


def test_growth_error():
    # Each sign on one oriented electric edge can err independently by 1e-6.
    links, curls = ss.observe(0, 0)
    eps = arb("1e-6")
    e = [[arb(str(v), eps) for v in row] for row in links[:3]]
    widths = [6, 6, 6, 10, 6, 10, 6]
    x = [
        [arb(str(v), n * eps) for v, n in zip(row, widths, strict=True)]
        for row in curls[:2]
    ]
    rho, ratio, _ = ss.first(e, x)
    assert abs((ratio.sqrt() / rho).log()) < 0.000041
    assert abs(ratio / rho - 1) < 0.000060
