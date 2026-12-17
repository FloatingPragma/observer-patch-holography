"""Finite-flank proof on all charge words and the registered v5 signed replay."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import acos, cos, pi, sqrt
from pathlib import Path

import numpy as np

from . import gap_escape as e

DATA = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())


def test_all_flanks_and_electric_floor():
    shifts = set()
    electric = []
    for upper in combinations(range(10), 2):
        for lower in combinations(sorted(set(range(10)) - set(upper)), 2):
            q = [0 if i in upper else -3 if i in lower else 1 for i in range(10)]
            cuts = [sum(q[: i + 1]) for i in range(9)]
            electric.append(sum(x * x for x in cuts))
            if upper != (4, 5):
                continue
            for k in (3, 5):
                old = cuts[k]
                new = old + q[k + 1] - q[k]
                assert old != new
                shifts.add(abs(new * new - old * old))
    assert len(electric) == 1260 and min(electric) == 12
    assert shifts == {1, 7, 9, 15}
    # Alternating series lower bound for sinc and elementary bounds for pi.
    z = Q(31416, 40000) ** 2 + Q(15, 216) ** 2
    assert z < 1
    s = 1 - z / 6 + z**2 / 120 - z**3 / 5040
    assert (Q(314159, 400000) * s) ** 2 > Q(499, 1000)
    lim = e.limits()
    assert lim["paired"] < 0.9832 and lim["coherent_lines"] < 0.984
    assert lim["if_one_certain"] < 0.934 and lim["same_arm_two_dates"] < 0.751


def test_transferred_short_branch_error_box():
    # WAIT_CLOCK bounds at 1e-7 per input rate. A common sign is unnecessary here.
    low = Q(314159, 400000) - Q(21, 10**7)
    high = Q(31416, 40000) + Q(21, 10**7)
    chi = Q(1, 108) + Q(36, 10**7)
    z = high**2 + (15 * chi / 2) ** 2
    assert z < 1 and (low * (1 - z / 6 + z**2 / 120 - z**3 / 5040)) ** 2 > Q(499, 1000)
    angle = high + Q(9, 2) * chi * Q(63, 10**5)
    assert angle < Q(78543, 100000)
    assert cos((acos(0.501) - float(angle)) / 2) ** 2 < 0.9832


def test_actual_four_offsets_and_closed_split():
    g = e.o.c.profile.source.guide(False)
    use, _ = e.masks(g)
    layers = e.o.schedule()
    gates = [g.layer(layer) for layer in layers]
    for start in range(4):
        x = g.eye[:, use]
        for turn in gates[start:] + gates[:start]:
            x = turn @ x
        assert np.linalg.norm(x[use].toarray(), ord=2) < 0.501
    # Compression of the dressed swap on the middle event is zero.
    assert g.gates[3][0][use][:, use].nnz == 0


def test_late_rates_and_sharp_control():
    run = e.report()
    stops = run.pop("stops")
    charges = run.pop("D_odd_field_total")
    assert json.loads(json.dumps(run)) == {
        k: v for k, v in DATA.items() if k not in ("stops", "D_odd_field_total")
    }
    assert stops.keys() == DATA["stops"].keys()
    for t, row in stops.items():
        np.testing.assert_allclose(row, DATA["stops"][t], atol=3, rtol=0)
        p, neutral = np.array(row) / e.o.UNIT
        assert (neutral <= p).all()
        assert max(p[:3] + p[3:]) / 2 < e.limits()["paired"]
        np.testing.assert_allclose(p[:2], p[3:5], atol=2e-9, rtol=0)
    assert stops["0"][0][2] == e.o.UNIT == run["split_P_flanks_held_4"][0]
    h = e.o.transfer
    forecast = (1 - h(1)) * ((1 - h(8)) * (1 - h(9)) + h(8) * (1 - h(1)))
    assert abs(stops["4"][0][2] / e.o.UNIT - forecast) < 1e-9
    assert abs(stops["0"][0][5] / e.o.UNIT - forecast) < 1e-9
    np.testing.assert_allclose(charges, DATA["D_odd_field_total"], atol=3, rtol=0)
    for i, cap in enumerate((0.921, 0.856)):
        odd = charges[0][i] / e.o.UNIT + 0.001
        assert odd < 0.5 and 0.5 + sqrt(odd * (1 - odd)) < cap
        assert charges[2][i] / e.o.UNIT + 0.32 < pi / 4 + 1 / 9
