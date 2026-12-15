"""Pay for fresh held pairs, then discard the field chart before inference."""

from fractions import Fraction
from itertools import combinations, pairwise
import json
from math import ceil, floor

import networkx as nx
import numpy as np

from ..joint_price import bath, supplier
from ..pair_source import loops, pulse
from ..remote import payment
from . import inverse


TARGETS = (1207, 1204, 1197, 1189)
ATTEMPTS = 2**16
UNIT = Fraction(1, 108)
BIN = UNIT / 2**26


def scan(low, high):
    """Exact credit comparison including all bins at the first response."""
    step = ceil(high/UNIT)
    if not ((step-1)*UNIT+BIN < low <= high <= step*UNIT
            and step*UNIT+BIN < low+Fraction(1, 20)):
        raise ValueError("Unresolved threshold or second line")
    first = floor((step*UNIT-high)/BIN)
    last = floor((step*UNIT+BIN-low)/BIN)
    return step, first, last


def debit(record):
    step, first, last = record
    if not (step > 0 and 0 <= first <= last):
        raise ValueError("Invalid register bounds")
    return step*UNIT-(last+1)*BIN, step*UNIT+(1-first)*BIN


def prepare():
    if (bath.J != 3 or bath.CHI != float(UNIT) or supplier.BIN != float(BIN)
            or payment.SUCCESS < .18):
        raise ValueError("Review electric and register units")
    chart, d, curl = loops.geometry()
    pulse.certificate(chart, pulse.faces(chart)[0])
    graph = nx.Graph(chart.seams)
    groups = {}
    pairs = set()
    for v in TARGETS:
        stars = {a: set(graph[a]) for a in sorted(graph[v])[:2]}
        groups[v] = stars
        sites = set(stars).union(*stars.values())
        pairs.update(combinations(sorted(sites), 2))
    routes, writes = {}, []
    for i, j in sorted(pairs):
        path = nx.shortest_path(graph, i, j)
        if len(path) > 5:
            raise ValueError("Revisit the activation budget")
        routes[i, j] = path
        writes.append(loops.route(chart, dict.fromkeys(pairwise(path), -bath.J)))
    brackets = payment.bracket(d, curl, np.column_stack(writes))
    records = {}
    for (i, j), interval in zip(routes, brackets, strict=True):
        low, high = (int(t)*UNIT/loops.SCALE**2 for t in interval)
        # Reversing the source reverses both witnesses and preserves their norms.
        records[i, j] = scan(low, high)
        records[j, i] = scan(low, high)
    return groups, routes, records


def compare():
    groups, routes, records = prepare()
    books = {k: debit(r) for k, r in records.items()}
    result = []
    for target, stars in groups.items():
        v, price, spans = inverse.bounds(stars, books)
        if v != target:
            raise ValueError("Survey target changed")
        result.append(dict(holder=v, stars={a: sorted(row) for a, row in stars.items()},
                           average=float(price), either=float(2*price),
                           bypass=[[a, b, float(x)] for (a, b), x in spans.items()]))
    return dict(manifest_sha256=bath.source.waves.step.PIN, attempts=ATTEMPTS,
                miss_ceiling=len(records)*(1-.18**4)**ATTEMPTS,
                loads=[dict(path=path, forward=records[i, j], reverse=records[j, i])
                       for (i, j), path in routes.items()], results=result)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
