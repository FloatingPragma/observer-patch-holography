"""Replay oriented charge periods and their independent winding/stock pairing on two material cameras."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from ...electric import CHARGE_THIRDS
from ..receipts import matches
from .spatial_charge_periods import ScreenDual, sampled_degree
from .spatial_charge_source import (
    CATALOGUE, CATALOGUE_RECEIVER, HELD, PRIMARY, catalogue_camera, source_camera, source_runs, traverse,
)


OUT = Path(__file__).with_name("spatial-degree.json")
PRIMARY_ROUTE = (PRIMARY[0], 1557806857, 1557806859)
HELD_ROUTE = (HELD[1], 1557806864, 1557806496)
CATALOGUE_ROUTE = (CATALOGUE[0], CATALOGUE_RECEIVER)
WAITS = (0, 1, 3)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def subtract(a, b):
    return {key: value - b[key] for key, value in a.items()}


def charge(snapshot):
    return {p: CHARGE_THIRDS[s] for p, s in snapshot.stocks.items()}


class BasisAudit:
    """Compare every primitive basis period to owner indices inferred from the walk."""

    def __init__(self, dual):
        self.dual = dual
        self.indices = {edge: dual.indices(dual.fundamental_cycle(edge)) for edge in dual.chords}

    def check(self, flux, thirds):
        measured = self.dual.classify(flux)
        sources = {p: q for p, q in thirds.items() if q}
        for chord, indices in self.indices.items():
            paired = sum(i * sources.get(p, 0) for p, i in indices.items())
            require(measured.periods[chord] == Fraction(paired, 3), "Period and spatial stock pairing differ")
        return measured


def distribution(values):
    return {str(k): n for k, n in sorted(Counter(values).items())}


def basis_record(result):
    vector = [[a, b, str(value)] for (a, b), value in result.periods.items()]
    return {"period_group_generator_e": str(result.generator), "circle_section": result.integral,
            "basis_period_counts_e": distribution(result.periods.values()),
            "basis_sha256": sha256(json.dumps(vector, separators=(",", ":")).encode("ascii")).hexdigest()}


def enclosure(dual, owners):
    region = dual.measurable_region(owners)
    walks = dual.contours(region)
    require(len(walks) == 1 and dual.indices(walks[0]) == dict.fromkeys(region, 1),
            "Frozen readout requires one positively oriented primitive enclosure")
    return walks[0]


def observe(dual, circuits, flux):
    return {name: str(dual.period(c, flux)) for name, c in circuits.items()}


def history(audit, circuits, reads):
    """Field updates may change individual seams while preserving the period on every cycle."""
    initial = None
    fields = []
    for flux, matter in reads:
        basis = audit.check(flux, matter)
        meters = observe(audit.dual, circuits, flux)
        if initial is None:
            initial = flux, basis, meters
        original, original_basis, original_meters = initial
        require(basis.periods == original_basis.periods and meters == original_meters, "Period changed during wait")
        fields.append(sum(value != original[k] for k, value in flux.items()))
    return {"basis": basis_record(original_basis), "enclosures_e": original_meters,
            "changed_enrolled_seams_from_tick_zero": fields}


def alias_control(dual, circuit, flux):
    coarse, step = dual.sample_phases(circuit, flux, 1)
    subdivisions = int(2 * step) + 1
    fine, smaller = dual.sample_phases(circuit, flux, subdivisions)
    degree = sampled_degree(fine)
    require(smaller < Fraction(1, 2) and degree == dual.period(circuit, flux), "Unresolved fine phase record")
    return {"lifted_turns": degree, "coarse_shortest_arc_degree": sampled_degree(coarse),
            "coarse_phases_turns": list(map(str, coarse)), "largest_coarse_step_turns": str(step),
            "subdivisions": subdivisions, "largest_fine_step_turns": str(smaller),
            "sub_half_step_degree": degree}


def compare(camera, audit, birth, route):
    dual = audit.dual
    run = source_runs(camera, birth, route, waits=WAITS)
    circuits = {name: enclosure(dual, owners) for name, owners in (
        ("origin", [route[0]]), ("destination", [route[-1]]), ("route", route))}
    other, = set(birth) - {route[0]}
    try:
        dual.measurable_region([other])
    except ValueError:
        other_visible = False
    else:
        other_visible = True
        circuits["other_birth_port"] = enclosure(dual, [other])
    by_placement = {}
    for branch in run.limbs:
        previous = by_placement.setdefault(branch.charged_at_birth, branch)
        require(previous.parked == branch.parked and previous.transported == branch.transported,
                "Collar outcomes give distinguishable spatial histories in one placement")
    panels = []
    for position, branch in sorted(by_placement.items()):
        stops = {}
        for name, series in (("parked", branch.parked), ("transported", branch.transported)):
            stops[name] = history(audit, circuits, [(series[t].flux, charge(series[t])) for t in WAITS])
        differences = [(subtract(branch.transported[t].flux, branch.parked[t].flux),
                        subtract(charge(branch.transported[t]), charge(branch.parked[t]))) for t in WAITS]
        stops["transported_minus_parked"] = history(audit, circuits, differences)
        panels.append({"charged_birth_port": position, "records": stops})
    blank = history(audit, circuits, [(run.blank[t].flux, charge(run.blank[t])) for t in WAITS])
    record = {"camera_sha256": camera.archive_sha256, "rank": camera.births[birth].rank, "birth": list(birth),
              "route": list(route), "exterior_colours": list(run.references),
              "camera_counts": {"physical_hexagons": len(dual.faces), "physical_gateways": len(camera.gateways),
                                "enrolled": len(camera.edges), "dual_crossings": len(dual.dual),
                                "independent_cycles": len(dual.chords)},
              "other_birth_port_has_closed_enclosure": other_visible,
              "circuits": {name: {"owners": sorted(dual.indices(c)), "ccw_crossings": list(map(list, c))}
                           for name, c in circuits.items()},
              "heralds": [{"collar": list(b.collar), "amplitude": str(b.amplitude),
                           "charged_birth_port": b.charged_at_birth} for b in run.limbs],
              "branches": panels, "blank": blank}
    if birth == PRIMARY:
        field = by_placement[route[0]].parked[0].flux
        record["charged_origin_alias_at_tick_0"] = alias_control(dual, circuits["origin"], field)
        a = by_placement[route[0]].parked[0].flux
        b = by_placement[route[0]].transported[0].flux
        midpoint = {k: (Fraction(v) + b[k]) / 2 for k, v in a.items()}
        split = dual.classify(midpoint)
        measured = observe(dual, circuits, midpoint)
        require(split.generator == Fraction(1, 2) and measured["origin"] == measured["destination"] == "-1/2"
                and measured["route"] == "-1", "Unresolved synthetic half pair")
        record["synthetic_field_midpoint"] = {"basis": basis_record(split), "enclosures_e": measured}
    if birth == HELD:
        field = by_placement[other].parked[1].flux
        record["neutral_origin_alias_at_tick_1"] = alias_control(dual, circuits["origin"], field)
    return record


def colour_control(camera, audit, exterior):
    """Place one of the three native compensation stocks inside the observable camera."""
    _, distances = traverse(camera.physical_neighbors, PRIMARY_ROUTE)
    dual = audit.dual
    colour = min(p for p, d in distances.items() if d >= 10 and p not in dual.boundary
                 and all(tuple(sorted((p, q))) in dual.dual for q in camera.physical_neighbors[p]))
    run = source_runs(camera, PRIMARY, PRIMARY_ROUTE, waits=(0,), references=(colour, *exterior[1:]))
    charged = next(b for b in run.limbs if b.charged_at_birth == PRIMARY_ROUTE[0]).parked[0]
    result = audit.check(charged.flux, charge(charged))
    require(result.generator == Fraction(1, 3) and not result.integral, "Unresolved native third")
    local = ScreenDual.from_camera(camera.gateways, camera.edges, [p for p, d in distances.items() if d <= 4])
    local_class = BasisAudit(local).check(charged.flux, charge(charged))
    require(local_class.generator == 1 and local_class.integral, "Electron neighborhood lost its degree")
    circuits = {"colour": dual.star(colour), "charged": enclosure(dual, [PRIMARY_ROUTE[0]])}
    return {"compensation_sites": list(run.references), "enclosures_e": observe(dual, circuits, charged.flux),
            "whole_camera": basis_record(result), "local_physical_radius_about_route": 4,
            "local_independent_cycles": len(local.chords), "local_camera": basis_record(local_class)}


def report():
    camera = source_camera()
    full = BasisAudit(ScreenDual.from_camera(camera.gateways, camera.edges))
    primary = compare(camera, full, PRIMARY, PRIMARY_ROUTE)
    catalogue = catalogue_camera()
    small = BasisAudit(ScreenDual.from_camera(catalogue.gateways, catalogue.edges))
    return {"calibration": "three outward seam thirds per positive turn", "free_ticks": list(WAITS),
            "rank49": primary, "rank5": compare(camera, full, HELD, HELD_ROUTE),
            "catalogue_rank1": compare(catalogue, small, CATALOGUE, CATALOGUE_ROUTE),
            "observable_native_colour": colour_control(camera, full, primary["exterior_colours"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    elif args.verify:
        require(matches(OUT, result), "Spatial charge periods differ from the deposited receipt")
        print("Verified the spatial charge periods on both Level 202 cameras.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
