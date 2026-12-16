"""Plan a static correction using only the observers' reciprocal network and weights."""

from dataclasses import dataclass
from fractions import Fraction

import networkx as nx
import numpy as np
from scipy.sparse.linalg import splu

from ..bearings import solid, survey
from ..mobile import bounds, purchases


BASE = 2
POT = 2**44
TICKS = bounds.TICKS
UNIT = 108*purchases.FINE


@dataclass(frozen=True)
class Schedule:
    park: int
    adjustment: dict
    error: Fraction


def reference_weights(live):
    """Attach each recovered tetrahedron to the holder reporting its three corners."""
    rec = survey.reconstruct(survey.acquire()[0])
    solid.bands(rec)
    vertices = solid.coordinates(rec, *solid.solve(rec))
    _, mesh, skipped = solid.triangles(rec)
    total, smallest = solid.cover(vertices, mesh)
    faces = [set(map(int, row.indices)) for row in rec.edges.tocsr()]
    weight = dict.fromkeys(live, 0)
    found = set()
    for home, ports in rec.ports.items():
        triangle = tuple(sorted(set().union(*(faces[i] for i in ports))))
        if len(triangle) != 3 or not set(skipped).isdisjoint(triangle):
            continue
        if triangle in found or home not in live:
            raise ValueError("No unique reporting holder")
        found.add(triangle)
        weight[home] = abs(solid.determinant(*(vertices[j] for j in triangle)))
    if (found != set(mesh) or total != sum(weight.values()) or smallest*10**9 <= 4*solid.SCALE**3
            or any(sum(x*x for x in v)*10**6 >= (39*solid.SCALE)**2 for v in vertices)):
        raise ValueError("Unresolved reference volume")
    # Two times the determinant allowance divided by the recorded sum.
    variation = Fraction(2*len(found)*solid.SCALE**3, 10**11*total)
    return dict(observers=dict.fromkeys(live, 1), ports=dict(live.degree), volume=weight), variation


def schedule(graph, park, weights):
    """Implement the mean return voltage. No purchase price enters this map."""
    if (park in weights or set(weights)-set(graph) or
            not all(isinstance(v, int) and v >= 0 for v in weights.values())):
        raise ValueError("Invalid reference")
    total = sum(weights.values())
    if not total or not nx.is_connected(graph):
        raise ValueError("Unresolved return")
    order = [park]+sorted(set(graph)-{park})
    lap = nx.laplacian_matrix(graph, nodelist=order).tocsc()
    load = [weights.get(x, 0) for x in order[1:]]
    proposed = splu(lap[1:, 1:].astype(float)).solve(np.array([w/total for w in load]))
    voltage = dict(zip(order, [0]+[round(float(u)*POT) for u in proposed], strict=True))
    residual = sum(abs(total*sum(voltage[x]-voltage[y] for y in graph[x])
                       -POT*weights.get(x, 0)) for x in order[1:])
    depth = max(nx.single_source_shortest_path_length(graph, park).values())
    mean = sum(voltage[x]*w for x, w in weights.items())
    # c = 1/12. The numerator excludes the common controller base.
    adjustment = {x: UNIT*BASE+round(Fraction(UNIT*(mean-2*total*voltage[x]), 12*POT*total))
                  for x in weights}
    if min(adjustment.values()) < 0:
        raise ValueError("Increase in apparatus price must be nonnegative")
    error = Fraction(3*depth*residual, 12*total*POT)+Fraction(1, 2*UNIT)
    if error > Fraction(1, 10**7):
        raise ValueError("Insufficient voltage resolution")
    return Schedule(park, adjustment, error)


def held(chart, d, curl, graph, sites, park):
    """Independent gradient and feasible field witnesses for the actual charges."""
    routes = nx.single_source_shortest_path(graph, park)
    pairs = purchases.witnesses(chart, d, curl, [routes[x] for x in sites])
    return dict(zip(sites, pairs, strict=True))


def paid(sites, fields, setting):
    """Enclose every held price including the applied controller, less its base."""
    scale = 108*purchases.SCALE**2
    if scale % UNIT:
        raise ValueError("Incompatible receipt denominators")
    rows = []
    for x in sites:
        lo, hi = fields[x]
        change = (setting.adjustment[x]-BASE*UNIT)*(scale//UNIT)
        rows.append(((lo+change)*TICKS//scale, -((-(hi+change)*TICKS)//scale)))
    if not all(0 <= lo <= hi < TICKS for lo, hi in rows):
        raise ValueError("Check the range of static prices")
    return np.array(rows, dtype=np.int64).T


def compare(chart, d, curl, graph, live, parks):
    weights, variation = reference_weights(live)
    sites = sorted(live)
    # Freeze all controller settings before computing any price witnesses.
    settings = {name: [schedule(graph, p, w) for p in parks] for name, w in weights.items()}
    bills = {p: held(chart, d, curl, graph, sites, p) for p in parks}
    output, envelopes, per_park = {}, {}, {}
    for name, runs in settings.items():
        prices = [paid(sites, bills[c.park], c) for c in runs]
        per_park[name] = dict(zip(parks, prices, strict=True))
        lo = np.minimum.reduce([row[0] for row in prices])
        hi = np.maximum.reduce([row[1] for row in prices])
        error = max(c.error for c in runs)
        if int(max(hi-lo)) > 2*error*TICKS+100:
            raise ValueError("The scheduled parks disagree")
        envelopes[name] = (lo, hi)
        output[name] = dict(minimum=float(lo.min()/TICKS), maximum=float(hi.max()/TICKS),
                            contributors=sum(bool(w) for w in weights[name].values()),
                            controller_error=float(error), park_width=float(max(hi-lo)/TICKS))
    return envelopes, output, float(variation), per_park
