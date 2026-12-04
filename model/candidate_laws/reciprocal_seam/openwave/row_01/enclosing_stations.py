"""Charge recovery from disjoint sets of enrolled exterior electric readings."""

import argparse
from collections import Counter, deque
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import pairwise
import json
from numbers import Rational
from pathlib import Path

from ...electric import CHARGE_THIRDS, ElectricField, swap_term
from ..receipts import matches
from .spatial_charge_periods import ScreenDual
from .spatial_charge_source import HELD, PRIMARY, source_camera, source_runs


OUT = Path(__file__).with_name("enclosing-stations.json")


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Enclosure:
    route: tuple
    regions: tuple
    rims: tuple


def enclosure(sites, gateways, enrolled, birth):
    """Choose cuts and a booked route using geometry and enrollment alone."""
    physical = {p: [] for p in sites}
    for edge in gateways:
        a, b = edge
        physical[a].append((b, edge))
        physical[b].append((a, edge))
    # An unreadable link has zero distance. Its two owners are on the
    # same side of every cut, regardless of their unreported electric flux.
    start, partner = birth
    distance = {start: 0}
    queue = deque([start])
    while queue:
        a = queue.popleft()
        for b, edge in physical[a]:
            cost = int(edge in enrolled)
            step = distance[a] + cost
            if b not in distance or step < distance[b]:
                distance[b] = step
                (queue.append if cost else queue.appendleft)(b)
    require(len(distance) == len(sites), "Disconnected physical aperture")
    # Interior owners of this camera have three physical ports. Stop before
    # any aperture-edge owner so no boundary needs an off-camera reading.
    clipping = min(distance[p] for p in sites if len(physical[p]) != 3)
    parent = {start: None}
    queue = deque([start])
    while queue:
        a = queue.popleft()
        for b, edge in sorted(physical[a]):
            if (edge in enrolled and b != partner and b not in parent
                    and distance[b] == distance[a] + 1 and distance[b] <= clipping):
                parent[b] = a
                queue.append(b)
    stop = min(parent, key=lambda p: (-distance[p], p))
    route = [stop]
    while route[-1] != start:
        route.append(parent[route[-1]])
    route.reverse()
    # Keep both birth owners inside the first shell. A parked unit at either
    # birth end then gives the same absolute reference for the two heralds.
    radii = range(max(1, distance[partner]), distance[stop])
    regions = tuple(frozenset(p for p in sites if distance[p] <= r) for r in radii)
    rims = []
    seen = set()
    for region in regions:
        oriented = tuple((edge, 1 if edge[0] in region else -1) for edge in sorted(gateways)
                         if (edge[0] in region) != (edge[1] in region))
        edges = {edge for edge, _ in oriented}
        require(edges and edges <= enrolled and edges.isdisjoint(seen), "Incomplete or repeated rim")
        require(all(len(physical[p]) == 3 for p in region), "Clipped enclosure")
        rims.append(oriented)
        seen.update(edges)
    require(len(rims) >= 3, "Too few independent enclosures")
    return Enclosure(tuple(route), regions, tuple(rims))


def reports(rims, flux):
    """Sum a complete rim in e. Missing or malformed exact readings erase that rim."""
    readings = []
    for rim in rims:
        total = Fraction()
        for edge, sign in rim:
            value = flux.get(edge)
            if isinstance(value, bool) or not isinstance(value, Rational):
                readings.append(None)
                break
            total += sign * Fraction(value)
        else:
            readings.append(total / 3)
    return tuple(readings)


def decode(readings, errors):
    """Recover a common reading with a declared budget of faulty, unerased rims."""
    require(type(errors) is int and errors >= 0, "Invalid error budget")
    counts = Counter(x for x in readings if x is not None)
    n = sum(counts.values())
    if n <= 2 * errors:
        return None
    value, k = counts.most_common(1)[0]
    return value if k >= n - errors else None


def fault_limit(rims, parked, moved):
    """Construct two native words and an ambiguous observation at the distance bound."""
    metered = {edge for rim in rims for edge, _ in rim}
    changed = sorted(e for e in metered if parked[e] != moved[e])
    d = len(rims)
    require(len(changed) == d and all(sum(e in changed for e, _ in rim) == 1 for rim in rims),
            "The booked trip does not attain the cut-distance bound")
    k = (d - 1) // 2
    observed = {e: parked[e] for e in metered}
    for e in changed[:k]:
        observed[e] = moved[e]
    require(decode(reports(rims, observed), k) == -1, "Recoverable errors hide the unit")
    # Erase d-2k readings. The same remaining word has exactly k discrepancies
    # from each placement. No receiver of these records can disambiguate it.
    for e in changed[k:d-k]:
        del observed[e]
    require(all(sum(observed[e] != word[e] for e in observed) == k for word in (parked, moved))
            and decode(reports(rims, observed), k) is None, "Ambiguous fault control")
    return {"minimum_distinct_seam_reports": d, "arbitrary_errors_corrected": k,
            "erasures_corrected_alone": d-1, "ambiguous_errors_each": k,
            "ambiguous_erasures": d-2*k}


def half_current(camera, route, start, waits):
    """Comparison booking: exchange the same stocks but deposit half their native current."""
    stocks = start.stocks.copy()
    field = ElectricField(camera.edges, start.flux, faces=camera.faces)
    for a, b in pairwise(route):
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        require(abs(term.flux - term.prior_flux) == 3, "Missing charged booking on the comparison arm")
        field.apply_term(a, b, replace(term, flux=(term.flux + term.prior_flux) / 2))
        stocks[a], stocks[b] = term.left, term.right
    for tick in range(max(waits) + 1):
        if tick in waits:
            divergence = field.divergence()
            residual = {p: divergence.get(p, 0) - CHARGE_THIRDS[s] for p, s in stocks.items()
                        if divergence.get(p, 0) != CHARGE_THIRDS[s]}
            require(residual == {route[0]: Fraction(-3, 2), route[-1]: Fraction(3, 2)},
                    "Changed current must leave opposite endpoint budget errors")
            yield tick, {e: field.read(*e) for e in camera.edges}
        if tick < max(waits):
            field.step(Fraction(1, 3))


def panel(camera, dual, birth):
    enclosure_set = enclosure(camera.sites, camera.gateways, set(camera.edges), birth)
    route, regions, rims = enclosure_set.route, enclosure_set.regions, enclosure_set.rims
    # Give a second observer an exterior measurement of the actual remote stop.
    receiving_region = dual.measurable_region([route[-1]])
    require(regions[0].isdisjoint(receiving_region), "Joint pointer regions overlap")
    receiving_rim = dual.contours(receiving_region)
    birth_observers = {owner for edge, _ in rims[0] for owner in edge}
    stop_observers = {owner for walk in receiving_rim for edge in walk for owner in edge}
    require(birth_observers.isdisjoint(stop_observers), "Joint receivers share a reporting station")

    def joint_reading(flux):
        # The two receivers use only their own boundary crossings.
        near, = reports((rims[0],), flux)
        far = sum(dual.period(walk, flux) for walk in receiving_rim)
        return near, far

    run = source_runs(camera, birth, route)
    require(not set(run.references).intersection(regions[-1] | receiving_region), "Enclosed colour reference")
    weights = Counter()
    waits = sorted(run.blank)
    for tick in waits:
        require(set(reports(rims, run.blank[tick].flux)) == {0}
                and joint_reading(run.blank[tick].flux) == (0, 0), "Blank shells")
        for limb in run.limbs:
            parked = reports(rims, limb.parked[tick].flux)
            moved = reports(rims, limb.transported[tick].flux)
            pair = joint_reading(limb.transported[tick].flux)
            expected = (0, -1) if limb.charged_at_birth == birth[0] else (-1, 0)
            require(set(parked) == {-1} and joint_reading(limb.parked[tick].flux) == (-1, 0)
                    and pair == expected and set(moved) == {pair[0]}, "Unexpected enclosed charge")
            if tick == 0:
                weights[pair] += limb.amplitude**2
    require(weights == {(0, -1): Fraction(1, 2), (-1, 0): Fraction(1, 2)}, "Incomplete joint outcomes")
    moving = next(limb for limb in run.limbs if limb.charged_at_birth == birth[0])
    parked, moved = moving.parked[0].flux, moving.transported[0].flux
    limit = fault_limit(rims, parked, moved)
    for tick, half in half_current(camera, route, moving.parked[0], waits):
        p, q = moving.parked[tick].flux, moving.transported[tick].flux
        require(all(2 * half[e] == p[e] + q[e] for e in p), "Inconsistent independent half-current replay")
        require(joint_reading(half) == (Fraction(-1, 2), Fraction(-1, 2))
                and set(reports(rims, half)) == {Fraction(-1, 2)}, "Two separately resolved half readings")
    return {"rank": camera.births[birth].rank, "birth": list(birth), "booked_route": list(route),
            "compensators": list(run.references), "distant_region": sorted(receiving_region),
            "joint_reporting_stations": {"birth": sorted(birth_observers), "stop": sorted(stop_observers)},
            "waits": waits, "enrolled_seams_per_rim": list(map(len, rims)),
            "distance_certificate_at_stop": limit,
            "joint_readings_and_weights_e": [[int(a), int(b), str(w)] for (a, b), w in sorted(weights.items())],
            "changed_booking_current_e": ["-1/2", "-1/2"],
            "changed_booking_flux_minus_material_e": ["-1/2", "1/2"]}


def experiment():
    camera = source_camera()
    dual = ScreenDual.from_camera(camera.gateways, camera.edges)
    return {"camera_sha256": camera.archive_sha256,
            "panels": [panel(camera, dual, birth) for birth in (PRIMARY, HELD)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.verify:
        require(matches(OUT, result), "Different enclosed charge receipt")
    elif args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
