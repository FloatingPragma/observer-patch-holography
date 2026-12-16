"""How small a uniform link bound permits the measured guide as a straight line?"""

import json
from fractions import Fraction
from math import comb

import networkx as nx

from .....openwave.row_26 import priority_echo
from ..joint_price import bath


def stops(path):
    """Derive both directed waits from the actual time ordering of the enrolled path."""
    measured = json.loads(priority_echo.OUT.read_text(encoding="utf-8"))
    rec = measured["with_departures"]
    layers, _ = priority_echo.w.calendar()
    if (len(path) != 200 or len(set(path)) != 200 or len(layers) != 5
            or measured["manifest"] != bath.source.waves.step.PIN):
        raise ValueError("Check guide release or clock")
    order = {int(e): k for k, layer in enumerate(layers) for e in layer}
    if set(order) != set(range(len(path)-1)) or sum(map(len, layers)) != len(order):
        raise ValueError("Need one visit per link")
    waits = [1]+[(order[i]-order[i-1]) % 5 for i in range(1, len(order))]+[1]
    if min(waits) < 1 or waits != rec["wait_right"]:
        raise ValueError("Check waiting convention")
    # Each extra period adds five writes. Endpoints carry the two boundary waits.
    twice = [5*i+waits[0]-d for i, d in enumerate(waits)]
    if twice != rec["length_twice"]:
        raise ValueError("Check additive return calibration")
    return twice


def fit(live, path, positions, units):
    """Sharp Lipschitz constant for any extension. Verify by integer arithmetic."""
    ratio, violations, witness = Fraction(), 0, None
    for i, a in enumerate(path):
        steps = nx.single_source_shortest_path_length(live, a)
        for j in range(i+1, len(path)):
            b = path[j]
            bound = Fraction(positions[j]-positions[i], units*steps[b])
            violations += int(bound > 1)
            if bound > ratio:
                ratio, witness = bound, (a, b)
    # Independent reconstruction by shortest paths with a common auxiliary origin.
    # Work in units of 1/(units * denominator). All weights are nonnegative.
    step = units*ratio.numerator
    pins = dict(zip(path, (p*ratio.denominator for p in positions), strict=True))
    augmented = nx.Graph()
    augmented.add_weighted_edges_from((a, b, step) for a, b in live.edges)
    augmented.add_weighted_edges_from((-1, a, p) for a, p in pins.items())
    coord = nx.single_source_dijkstra_path_length(augmented, -1)
    if (any(coord[a] != p for a, p in pins.items()) or
            max(abs(coord[a]-coord[b]) for a, b in live.edges) != step):
        raise ValueError("Cannot reproduce the proposed bound")
    a, b = witness
    return dict(violations=violations, ratio=[ratio.numerator, ratio.denominator],
                witness=witness, indices=(path.index(a), path.index(b)),
                route=nx.shortest_path(live, a, b))


def compare(live):
    path = list(priority_echo.w.step.SITES)
    if not all(live.has_edge(a, b) for a, b in zip(path, path[1:])):
        raise ValueError("Lost common contacts")
    lengths = stops(path)
    return dict(pairs=comb(len(path), 2),
                service=fit(live, path, lengths, 2),
                unit=fit(live, path, list(range(len(path))), 1))
