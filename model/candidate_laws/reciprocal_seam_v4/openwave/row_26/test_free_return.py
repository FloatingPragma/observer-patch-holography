"""Sharp transfer, matched blank, and detuned launch on the frozen v4 instrument."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import pi

import numpy as np
import pytest

from ..row_23.free_payment import field
from . import free_return as fr, hidden_face as hf


def test_receipt_and_prediction_from_one_early_comparison():
    report = fr.report()
    stored = json.loads(fr.OUT.read_text())
    replay = json.loads(json.dumps(report))
    for row, original in zip(replay["cases"], stored["cases"], strict=True):
        for key in ("early", "early_prediction"):
            np.testing.assert_allclose(
                row.pop(key), original.pop(key), atol=1e-12, rtol=0
            )
    assert replay == stored
    for t, case in zip((-1, 0, 1), report["cases"], strict=True):
        assert list(map(F, case["payments"])) == [F(t, 27), 0]
        assert F(case["pulse"]) == F(8, 81)
        assert sum(map(F, case["six"])) == 11 + 9 * t
        p, odd, _ = case["early"][0]
        assert abs((pi / 4) * (0.5 - odd) / p - t / 27) < 1e-14
    minus, _, plus = report["cases"]
    assert abs(minus["early"][0][0] - plus["early"][0][0]) < 1e-14
    assert minus["early"][0][1] - plus["early"][0][1] > 0.046


def test_independent_free_steps_and_matched_parked_field():
    # Reconstruct both arms using integrated magnetic entries, not local densities.
    for case in json.loads(fr.OUT.read_text())["cases"]:
        p, (on, _) = fr.launch(case["t"])
        g = p.chart
        off = on.copy()
        b = [F()] * len(g.area)
        blank = b.copy()
        for j in (4, -4):
            field(g, on, b)
            field(g, off, blank)
            for link, jump in zip(p.pairs, (j, -j), strict=True):
                assert 2 * on[link] == -jump
                hf.add(on, link, jump)
        # Compare the terminal differences. The mixed electric-magnetic
        # term vanishes against the electric square on the difference.
        cost = sum(j * (off[e] - on[e]) for j, e in zip((4, -4), p.pairs, strict=True))
        assert (
            cost
            == sum((v - w) ** 2 / a for v, w, a in zip(b, blank, g.area, strict=True))
            == F(32, 3)
        )
        assert cost * hf.pw.CHI == F(case["pulse"])


WITNESSES = (
    (7765, 7767),
    (7408, 7411),
    (7432, 7435),
    (7409, 7420),
    (7765, 7773),
    (7733, 7735),
)


@pytest.mark.parametrize("dart", WITNESSES)
def test_resonant_exterior_with_unknown_magnetic_start(dart):
    # Engineer an independent launch at fixed charge. At write one the
    # change is alpha. At write two the magnetic difference vanishes.
    p, (e, _) = fr.launch(0)
    g = p.chart
    alpha = defaultdict(F)
    for edge in g.boundary[g.face(*(1597170000 + x for x in dart))]:
        hf.add(alpha, edge, 9)

    assert sum(bool(alpha[e]) for e in fr.SIX) == 1

    def curl(E, i):
        return sum(E[d] for d in g.boundary[i]) / (9 * g.area[i])

    delta = alpha.copy()
    for i, face in enumerate(g.boundary):
        for edge in face:
            hf.add(delta, edge, -curl(alpha, i))
    for edge in delta:
        e[edge] += delta[edge]
    z = [curl(alpha, i) + curl(delta, i) for i in range(len(g.area))]
    assert any(z)
    # Scaling this perturbation by 36 gives integral initial E and integrated b.
    assert all((36 * d).denominator == 1 for d in delta.values())
    assert all(
        (36 * 3 * a * v).denominator == 1 for a, v in zip(g.area, z, strict=True)
    )
    labels = {
        p.faces["homes"][x]: k for x, k in zip(hf.pw.ORDER, fr.TYPES, strict=True)
    }
    fr.check_charges(e, labels)
    taps, phi = fr.exterior_zero.ports(p)
    q = {v: hf.pw.CHARGE_THIRDS[labels.get(v, 0)] for v in phi}
    trace = [(e, z)]
    y = []
    for j in (4, -4):
        before = fr.balance.step(g, trace[-1])
        y.append(before[0][hf.LINKS[hf.YX]] - trace[-1][0][hf.LINKS[hf.YX]])
        after = before[0].copy()
        assert [fr.release(p, edge, after, labels) for edge in p.pairs] == [j, -j]
        trace.extend([before, (after, before[1])])
    first = {edge: trace[1][0][edge] for edge in taps}
    exact = fr.balance.cut(g, {p.hidden, *p.sides}, trace)[-1] * hf.pw.CHI
    assert exact == -F(1, 27)
    assert fr.from_resonance(p, first, q, *y, 4) == exact
    assert fr.six_readings(p, {edge: trace[1][0][edge] for edge in fr.SIX}) == exact


def test_six_negative_circulations_are_a_lower_bound():
    p, _ = fr.launch(0)
    g = p.chart
    w = defaultdict(F)
    for f, weight in ((p.left, 1), (p.right, 1), (p.hidden, -2)):
        for edge in g.boundary[f]:
            hf.add(w, edge, weight)
    faces = {g.face(1597170000 + x, 1597170000 + y) for x, y in WITNESSES}
    assert len(faces) == 6
    for f in faces:
        assert all(e not in p.pairs and e[::-1] not in p.pairs for e in g.boundary[f])
        assert sum(w[e] for e in g.boundary[f]) == -1
        # Direct check of cancellation for the gradient of any potential.
        div = defaultdict(int)
        for x, y in g.boundary[f]:
            div[x] += 1
            div[y] -= 1
        assert not any(div.values())


def test_first_intermediate_observation_prevents_certain_return():
    p, (E, _) = fr.launch(0)
    edge = p.pairs[0]
    labels = dict(zip(edge, (5, 1), strict=True))
    sector = hf.pw.Sector([edge], labels, [int(E[edge])])
    one, two = sector.evolve(1), sector.evolve(2)
    assert abs(abs(two[1]) ** 2 - 1) < 1e-14
    monitored = sum(
        abs(one[i]) ** 2 * abs(sector.evolve(1, v)[1]) ** 2
        for i, v in enumerate(([1, 0], [0, 1]))
    )
    assert abs(monitored - 0.5) < 1e-14


def test_changed_circulation_cannot_be_rounded_to_a_free_transfer():
    for n, reason in [(1, "nonintegral"), (9, "certain transfer")]:
        p, state = fr.launch(0, [(1597177767, 1597177764, n)])
        E, _ = fr.balance.step(p.chart, state)
        bk = p.pairs[0]
        assert E[bk] == -2 - F(n, 9)
        with pytest.raises(ValueError, match=reason):
            fr.release(p, bk, E, dict(zip(bk, (5, 1), strict=True)))
        if n == 9:
            assert hf.pw.rates(bk, (5, 1), E[bk])[2] < 0.998
