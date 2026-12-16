"""Predict a released BC material comparison from two external field contrasts."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from ...dynamics import Sector, swap_term
from . import blind_gap as bg
from . import pulse_gap as pg

OUT = Path(__file__).with_suffix(".json")
DARTS = ((1597177413, 1597177415), (1597177413, 1597177421))
MASKS = ("empty", "BK DL", "CD AJ BK", "CD BK EF")


def replay(mask):
    """Two free writes and paired bookings. Keep a third Q answer in reserve."""
    chart, (bc, _, q), field = pg.survey()
    assert bc == bg.BC
    data = json.loads(pg.rf.OUT.with_name("settled_bc.json").read_text())
    homes = dict(zip(data["order"], data["guide"], strict=True))
    original = dict(zip(homes.values(), data["types"], strict=True))
    stocks = original.copy()
    e = defaultdict(F)

    def add(dart, inc):
        e[dart] += inc
        e[dart[::-1]] -= inc

    for edge, value in field.items():
        add(edge, value)
    for dart in DARTS:
        for edge in chart.boundary[chart.face(*dart)]:
            add(edge, 1)
    pairs = [] if mask == "empty" else mask.split()
    assert len(set("".join(pairs))) == 2 * len(pairs)
    # Include the backward cones of the local exterior and Q.
    for x in bc:
        for y in chart.rows[x]:
            if y > 0:
                list(chart.series((x, y), 2))
    list(chart.series(q, 3))
    b = [F(0)] * len(chart.area)
    history, answers = [e[bc]], []
    cost = F(0)
    for n in (1, 2, 3):
        for i, boundary in enumerate(chart.boundary):
            b[i] -= sum(e[d] for d in boundary) / 3
        for i, boundary in enumerate(chart.boundary):
            for d in boundary:
                add(d, b[i] / (3 * chart.area[i]))
        if n <= 2:
            for left, right in pairs:
                x, y = homes[left], homes[right]
                turn = swap_term(stocks[x], stocks[y], e[x, y])
                delta = turn.flux - e[x, y]
                stocks[x], stocks[y] = turn.left, turn.right
                cross = sum(
                    sign * b[i] / (3 * chart.area[i])
                    for sign, i in [(1, chart.face(x, y)), (-1, chart.face(y, x))]
                )
                cost += pg.CHI * delta * (2 * e[x, y] + delta - cross)
                add((x, y), delta)
            history.append(e[bc])
        if n == 2:
            assert stocks == original and e[bc].denominator == 1
            exterior = {
                x: sum(e[x, y] for y in chart.rows[x] if y > 0 and y not in bc)
                for x in bc
            }
            sector = Sector([bc], {x: stocks[x] for x in bc}, [int(e[bc])])
            assert tuple(exterior[x] for x in sector.owners) == sector.exterior
        if n >= 2:
            answers.append(e[q])
    return history, answers, cost


def ratio(rates):
    return (0.5 - rates[1]) / rates[0]


def report():
    readings = {m: replay(m) for m in MASKS}
    blank, off, _ = readings["empty"]
    # Separate calibration copies at relative cuts 0 and -1.
    r0, rm = [ratio(bg.measure(int(blank[0]) + k)) for k in (0, -1)]
    rows = {}
    for mask, (history, answers, work) in readings.items():
        q2, q3 = (a - b for a, b in zip(answers, off, strict=True))
        prediction = 21 * q2 - 18 * q3
        terminal = bg.measure(int(history[-1]))
        rows[mask] = dict(
            BC=list(map(str, history)),
            Q_contrasts=list(map(str, (q2, q3))),
            predicted_shift=str(prediction),
            work=str(work),
            rates=list(map(float, terminal)),
            inferred_shift=(ratio(terminal) - r0) / (r0 - rm),
        )
    return dict(
        darts=list(map(list, DARTS)),
        columns=["hop", "odd", "hop_two"],
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
