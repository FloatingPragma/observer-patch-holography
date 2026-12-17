"""One-clock returns around each of the two registered Q release rims."""

import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

from ..row_26 import q_exterior as ext
from ..row_26 import q_snapshot as snap
from ..row_26.q_strip import MANIFEST, link

OUT = Path(__file__).with_suffix(".json")

# Home first. Each port serves as both outgoing phase and electric receiver.
Q = (link(7456, 7412), link(7415, 7413), link(7458, 7459))
BK = (link(7787, 7784), link(7764, 7767), link(7765, 7786))
SIDES = (*combinations(Q, 2), *combinations(BK, 2), (Q[0], BK[0]))
# Two launch ports on one holder and one fixed mirror at each other corner.
SWITCH = {
    "Q": (link(7456, 7459), link(7456, 7432), link(7415, 7414), link(7458, 7413)),
    "BK": (link(7765, 7786), link(7765, 7773), link(7764, 7784), link(7787, 7785)),
}


def starts(g):
    p, h, sector, ids = ext.q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == MANIFEST
    for word, i in zip(ext.q.NAMES, ids, strict=True):
        charge = ext.q.sharp(h, sector, i, False)
        yield word, ext.q.fb.step(g, (charge, [F()] * len(g.area)))


def panel():
    g = ext.apparatus()[0]
    for directions, rim in ((Q, 12), (BK, 1)):
        assert len(set(sum(directions, ()))) == 6
        assert all(g.index[d] == rim for d in directions)
    for side, choices in zip((Q, BK), SWITCH.values(), strict=True):
        assert len(set(sum(choices, ()))) == 7 and choices[0][0] == choices[1][0]
        assert {d[0] for d in side} == {d[0] for d in choices}
    ports = tuple(dict.fromkeys(Q + BK + SWITCH["Q"] + SWITCH["BK"]))
    # At most six face crossings between launch (including the initial
    # charge background) and the last readout. Both endpoint balls suffice.
    source = set(ports)
    for _, (e, _) in starts(g):
        source.update(d for d, v in e.items() if v)
    size = len(g.area)
    ext.extend(g, source, 3)
    assert size == len(g.area)
    return g, ports


def report():
    g, ports = panel()
    waves = snap._responses(g, ports, ports, 3)
    first = {}
    for x, y in product(ports, repeat=2):
        i, j = ports.index(x), ports.index(y)
        for t, block in enumerate(waves[i], 1):
            value = block[j] / 6
            assert value == waves[j][t - 1][i] / 6
            if value:
                first[x, y] = t, F(int(value.p), int(value.q))
                break

    # Leading coefficients of the mirror contrasts, without fitting a date.
    sides = []
    for x, y in SIDES:
        t, k = first[x, y]
        assert t == (2 if (x, y) == SIDES[-1] else 1)
        sides.append(
            {
                "ends": [x[0], y[0]],
                "direct": str(k),
                "odd_write": 2 * t,
                "odd": str(k**2),
                "even_write": 2 * t + 1,
                "even_by_sender": [str(k**2 * first[z, z][1]) for z in (y, x)],
            }
        )
    mixed = [
        str(2 * first[x, y][1] * first[y, z][1] * first[z, x][1]) for x, y, z in (Q, BK)
    ]
    controls = {}
    for name, ports4 in SWITCH.items():
        results = [first[pair] for pair in product(ports4[:2], ports4[2:])]
        controls[name] = {
            "ports": [list(d) for d in ports4],
            "round_trips": [2 * t for t, _ in results],
            "direct": [str(k) for _, k in results],
            "odd": [str(k**2) for _, k in results],
        }
    return {
        "manifest": MANIFEST,
        "first_Q_BK": {
            w: [str(e[Q[0][::-1]]), str(e[BK[0][::-1]])] for w, (e, _) in starts(g)
        },
        "ports": [list(d) for d in Q + BK],
        "sides_and_bridge": sides,
        "mixed_3_Q_BK": mixed,
        "switch": controls,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
