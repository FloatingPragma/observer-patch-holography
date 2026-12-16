"""Two integral ports measure the signed response of matter after a field pulse."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ...dynamics import CHARGE_THIRDS, PHASE_DENOMINATOR, Sector, swap_term
from ..row_23 import blind_gap
from . import rail_flux, rail_work

OUT = Path(__file__).with_suffix(".json")
PAIRS = ("BK", "DL")
ORDER = "GABCDEHJKLF"
TYPES = (0, 1, 5, 1, 4, 1, 1, 1, 4, 5, 0)
LOOPS = {
    "I": [
        (1597177732, 1597177735, 2),
        (1597177733, 1597177735, -2),
        (1597177409, 1597177420, -1),
    ],
    "II": [
        (1597177412, 1597177456, -1),
        (1597177432, 1597177435, 3),
        (1597177733, 1597177735, 2),
        (1597176960, 1597177728, 1),
    ],
}
CHI = F(1, PHASE_DENOMINATOR)


def run(name, on):
    faces, reg = rail_work.survey()
    assert ORDER == rail_work.rm.NAMES
    home = faces["homes"]
    guide = [home[x] for x in ORDER]
    pairs = [(home[x], home[y]) for x, y in PAIRS]
    labels = dict(zip(guide, TYPES, strict=True))
    x = 1597177765
    labels[x] = 1
    chart = rail_flux.Chart(
        {v: r for v, *r in json.loads(rail_flux.OUT.read_text())["adjacency"]}
    )
    for link in pairs:
        list(chart.series(link, 2))
    E = defaultdict(F)

    def add(edge, amount):
        E[edge] += amount
        E[edge[::-1]] -= amount

    q = [CHARGE_THIRDS[t] for t in TYPES]
    for i, j, *_ in reversed(reg["edges"]):
        add((guide[i], guide[j]), -q[j])
        q[i] += q[j]
    assert q[0] == -1 and x in chart.rows[home["G"]]
    add((home["G"], x), -1)
    for a, b, n in LOOPS[name]:
        for edge in chart.boundary[chart.face(a, b)]:
            add(edge, n)
    magnetic = [F(0)] * len(chart.area)

    def check():
        sums = defaultdict(F)
        for (a, _), z in E.items():
            sums[a] += z
        assert all(sums[v] == CHARGE_THIRDS[t] for v, t in labels.items())
        assert all(z == 0 or v in labels for v, z in sums.items())
        return [E[k] for k in pairs]

    visits = [check()]
    payments = []
    jumps = []
    for _ in range(2):
        for i, boundary in enumerate(chart.boundary):
            magnetic[i] -= sum(E[e] for e in boundary) / 3
        for i, boundary in enumerate(chart.boundary):
            for edge in boundary:
                add(edge, magnetic[i] / (3 * chart.area[i]))
        check()
        work = F(0)
        if on:
            for a, b in pairs:
                old = E[a, b]
                step = swap_term(labels[a], labels[b], old)
                labels[a], labels[b] = step.left, step.right
                j = step.flux - old
                add((a, b), j)
                jumps.append(j)
                cross = sum(
                    s * magnetic[i] / (3 * chart.area[i])
                    for s, i in ((1, chart.face(a, b)), (-1, chart.face(b, a)))
                )
                work += CHI * j * (2 * old + j - cross)
        payments.append(work)
        visits.append(check())
    assert not on or jumps == [3, -3, -3, 3]
    assert [labels[h] for h in guide] == list(TYPES)
    return visits, payments


def rates(edge, stocks, flux):
    """A new isolated detector on a stopped copy. Its exterior is the actual remaining net flux."""
    if flux.denominator != 1:
        raise ValueError("material contact needs an integer electric reading")
    detector = Sector([edge], dict(zip(edge, stocks, strict=True)), [flux.numerator])
    u, w = edge
    assert dict(zip(detector.owners, detector.exterior, strict=True)) == {
        u: CHARGE_THIRDS[stocks[0]] - flux,
        w: CHARGE_THIRDS[stocks[1]] + flux,
    }
    v = detector.evolve(1)
    p = float(abs(v[1]) ** 2)
    odd = float(1 - np.vdot(v, v[detector.swaps[0]]).real) / 2
    return [p, odd, float(abs(detector.evolve(2)[1]) ** 2)]


def estimate(panel, g):
    def detuning_sum(rows):
        return g * sum((0.5 - odd) / p for p, odd, *_ in rows)

    a, b, c = [detuning_sum(panel[stop]) for stop in ("launch", "blank", "return")]
    return a - c, b - c


def report():
    faces, _ = rail_work.survey()
    # Only the two BC rate pairs calibrate the exchange angle.
    readings = json.loads(blind_gap.OUT.read_text())["measured"]
    g = blind_gap.decode(readings[0][:2], readings[1][:2])["exchange"]
    rows = {}
    for name in LOOPS:
        on, paid = run(name, True)
        off, _ = run(name, False)
        assert on[0] == off[0] == [0, 3]
        panel = {}
        cuts = {"launch": on[0], "blank": off[2], "return": on[2]}
        for k, values in cuts.items():
            panel[k] = [
                rates(
                    tuple(faces["homes"][c] for c in link),
                    tuple(TYPES[ORDER.index(c)] for c in link),
                    v,
                )
                for link, v in zip(PAIRS, values, strict=True)
            ]
        work, price = estimate(panel, g)
        corrected = CHI * sum(
            j * (b - r) for j, b, r in zip((3, -3), off[2], on[2], strict=True)
        )
        assert abs(work - float(sum(paid))) < 1e-13
        assert abs(price - float(corrected)) < 1e-13
        rows[name] = dict(
            circulations=LOOPS[name],
            stops={k: list(map(int, v)) for k, v in cuts.items()},
            jumps_paid=list(map(str, paid)),
            work=str(sum(paid)),
            pulse=str(corrected),
            rates=panel,
            material=[work, price],
            ratio=work / price,
        )
    return dict(
        release=faces["release"],
        manifests=faces["runs"],
        order=ORDER,
        types=TYPES,
        contacts=PAIRS,
        columns=["hop", "odd", "second_hop"],
        settings=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
