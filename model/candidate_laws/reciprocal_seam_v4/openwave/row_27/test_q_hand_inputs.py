"""When do the two hand neighbourhoods resolve the balanced Q groups?"""

from fractions import Fraction as F
from math import asin, exp, pi

import pytest

from ..row_26 import q_release as q

BASE = 1597170000
RIGHT = (BASE + 7765, BASE + 7773)


def panel():
    p, h, source, ids = q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert q.NAMES == ("AD", "AC", "BD", "BC")
    g = p.chart
    launch = [(q.sharp(h, source, i, False), [F()] * len(g.area)) for i in ids]
    first = [q.fb.step(g, state) for state in launch]
    assert all(d in g.index for e, _ in first for d, x in e.items() if x)
    second = [q.fb.step(g, state) for state in first]
    return g, h, launch, first, second


def local(g, homes, history):
    darts = sorted((x, y) for x in homes for y in g.rows[x] if y > 0)
    faces = sorted({g.index[d] for d in darts})
    return [
        tuple(e[d] for d in darts) + tuple(z[i] * 3 * g.area[i] for i in faces)
        for e, z in history
    ]


def test_incoming_electric_and_magnetic_means():
    g, h, entry, first, second = panel()
    assert q.CLOCK == (BASE + 7413, BASE + 7458)
    for pair in (q.CLOCK, RIGHT):
        assert all(not any(row) for row in local(g, pair, entry))
    left = local(g, q.CLOCK, first)
    right = local(g, RIGHT, first)
    assert all(not any(row) for row in left)
    assert right[0] == right[1] != right[2] == right[3]
    # One more hop on the right still leaves the same two classes.
    expanded = {y for x in RIGHT for y in g.rows[x] if y > 0}
    assert h["K"] not in expanded
    for stop in (entry, first):
        a, b, c, d = local(g, expanded, stop)
        assert a == b and c == d
    assert (BASE + 7415) in g.rows[q.CLOCK[0]]
    assert [9 * e[BASE + 7415, BASE + 7412] for e, _ in first] == [0, 2, -2, 0]
    assert h["K"] in g.rows[h["Y"]] and h["Y"] in expanded
    assert [9 * e[h["K"], h["B"]] for e, _ in first] == [9, 13, 13, 17]
    # Flux after the next electric shear. The following magnetic shear
    # leaves it unchanged. This is a computed intermediate, not a shutter.
    for dart, table in (
        (q.CLOCK, (0, 8, -8, 0)),
        ((h["G"], RIGHT[0]), (-87, -91, 5, 1)),
    ):
        f = g.index[dart]
        assert g.area[f] == 1
        for (e, z), (_, out), expected in zip(first, second, table, strict=True):
            after = 3 * z[f] - sum(e[d] for d in g.boundary[f]) / 3
            assert 54 * after == 162 * out[f] == expected


def slope(scores):
    ad, ac, bd, bc = scores
    return (ac + bd - ad - bc) / 2


def test_two_terminal_flags_and_registration():
    g, h, _, _, second = panel()
    assert [81 * e[RIGHT] for e, _ in second] == [2] * 4
    _, _, source, ids = q.apparatus()
    for dart, scaled, shift, square in (
        (q.CLOCK, (0, 8, -8, 0), -64, 64),
        ((RIGHT[0], h["G"]), (149, 153, -7, -3), 24, 624),
    ):
        assert g.area[g.index[dart]] == g.area[g.index[dart[::-1]]] == 1
        readings = [e[dart] for e, _ in second]
        assert [162 * x for x in readings] == list(scaled)
        assert slope(readings) == 0
        assert slope([(162 * x) ** 2 for x in readings]) == square
        for sign, bias in ((1, 0), (-1, 2)):
            fields = [sign * x + bias for x in readings]
            u = [162 * abs(x - round(x)) for x in fields]
            flag = [5 < x < 11 for x in u]
            assert flag == [False, True, True, False]
            for arm, predicted in ((1, 2 / 3), (-1, 1 / 3)):
                rates = q.rates(source, ids, arm * asin(1 / 3) / 2)
                seen = sum(p for p, hit in zip(rates, flag, strict=True) if hit)
                assert seen == pytest.approx(predicted, abs=2e-14, rel=0)
            assert slope([-(x**2) for x in u]) == shift
            assert slope(u) == (8 if dart == q.CLOCK else 0)
    assert exp(-12 * pi**2) / 3 < 1.23e-52


def test_hidden_word_control_and_tolerances():
    # A separate label-dependent gate can carry a slope by itself.
    # Without the gate the chance of reporting the A class is always 1/2.
    retained = (1, 0, 0, 1)
    answer = (1, 1, 0, 0)
    assert slope(answer) == 0
    assert slope([a * e for a, e in zip(answer, retained, strict=True)]) == -F(1, 2)
    # Sharp lower thresholds on the two signed contrasts in units of 162.
    for err in (F(), F(1, 10), F(3, 4)):
        q_min = (8 - err) ** 2 - err**2
        b_min = sum((x - err) ** 2 - (y + err) ** 2 for x, y in ((13, 9), (3, 7))) / 2
        assert q_min == 64 - 16 * err
        assert b_min == 24 - 32 * err >= 0
        assert q_min > 24 + 32 * err
