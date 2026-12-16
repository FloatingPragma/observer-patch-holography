"""What material readings on the three matched KB preparations distinguish."""

import itertools
import json
from fractions import Fraction as F
from math import asin, pi
from pathlib import Path

from ..row_26 import face_derivative as fd

OUT = Path(__file__).with_suffix(".json")
PREFIX = 1597170000
ROUTE = [7767, 7766, 7772, 7761, 7426]
EPS = 0.0005


def reach(g, labels, e):
    """Close the thirteen starting sites under all integral registered edges."""
    seen = set(labels)
    todo = list(seen)
    integral = set()
    fractional = set()
    while todo:
        x = todo.pop()
        for y in g.rows[x]:
            if y <= 0:
                continue
            assert x in g.rows[y]
            edge = min(x, y), max(x, y)
            if e[edge].denominator != 1:
                fractional.add(edge)
            else:
                integral.add(edge)
                if y not in seen:
                    todo.append(y)
                    seen.add(y)
    return seen, integral, fractional


def closed(g, labels, e, stage):
    seen, whole, blocked = reach(g, labels, e)
    # One step uses the two incident faces. Each further step adds one ring.
    size = len(g.area)
    for d in whole | blocked:
        list(g.series(d, stage - 1))
    assert len(g.area) == size
    return {
        "labels": [[x - PREFIX, labels.get(x, 0)] for x in sorted(seen)],
        "active": [[x - PREFIX, y - PREFIX, int(e[x, y])] for x, y in sorted(whole)],
        "blocked": [[x - PREFIX, y - PREFIX] for x, y in sorted(blocked)],
    }


def prior(p, labels, e):
    """Observed hops on fresh launch copies, without running the later source."""
    ids = [PREFIX + x for x in ROUTE]
    labels, e = labels.copy(), e.copy()
    success = 1.0
    for x, y in itertools.pairwise(ids):
        assert y in p.chart.rows[x] and x in p.chart.rows[y]
        assert labels[x] == 5 and not labels.get(y, 0)
        labels[y] = 0
        hop, odd, two = fd.bs.pw.iw.meter(p, (x, y), labels, e)
        if y == ids[-1]:
            return [success, success * hop, success * odd]
        success *= two
        fd.bs.fr.outside.add(e, (x, y), 3)
        labels[x], labels[y] = 0, 5
        fd.bs.fr.check_charges(e, labels)


def decode(rates, scale):
    arrive, hop, odd = rates
    return round((arrive / 2 - odd) / (3 * scale * hop) - 10.5)


def trial(level):
    p, labels, e, pairs, bk, *_ = fd.setup(level)
    g = p.chart
    route = prior(p, labels, e)
    angle, chi = fd.bs.calibration()
    predicted = decode(route, chi / angle)
    assert predicted == level
    start = labels.copy()
    z = [F()] * len(g.area)
    cost, _ = fd.bs.launch(p, labels, e, z, pairs)
    access = []
    face = g.index[bk[::-1]]
    magnetic = []
    for k in range(1, 4):
        e, z = fd.bs.fr.balance.step(g, (e, z))
        access.append(closed(g, labels, e, k))
        magnetic.append(3 * g.area[face] * z[face])
        if k == 1:
            away = e[PREFIX + 7742, PREFIX + 7743]
    response = magnetic[-1]
    assert response == F(1949 + predicted, 243)
    pay, _ = fd.bs.launch(p, labels, e, z, pairs)
    assert cost + pay == ["0"] * 6 and labels == start
    ab = p.faces["homes"]["A"], bk[0]
    assert e[ab] == 0
    sector = fd.bs.fr.pw.Sector((ab,), {a: labels[a] for a in ab}, (0,))
    assert sector.exterior == tuple(
        sum(e[x, y] for y in g.rows[x] if y > 0 and y not in ab) for x in sector.owners
    )
    hits = [float(abs(sector.evolve(k)[1]) ** 2) for k in range(1, 4)]
    return access, {
        "level": level,
        "route": route,
        "predicted_level": predicted,
        "H_first": str(away),
        "KB_final_b": str(response),
        "KB_power": str(sum(v**2 for v in magnetic) / g.area[face]),
        "AB": hits,
    }


def bounds(eps=EPS):
    radius = asin(2 * eps) / 6
    assert 9 * radius < pi / 4
    top = ((pi / 4 + radius) / (pi / 4 - radius)) ** 2
    return [1 / top, top]


def report():
    panels, trials = zip(*(trial(m) for m in (-1, 0, 1)))
    assert panels[0] == panels[1] == panels[2]
    return {
        "arms": list(trials),
        "access": panels[0],
        "route": ROUTE,
        "route_columns": "reach last_hop_and_reach minus_and_reach",
        "relative_clock_squared": bounds(),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
