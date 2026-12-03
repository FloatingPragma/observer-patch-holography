"""Read spatial Fourier preparations through actual Level 202 gateway circuits."""

import argparse
from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
from operator import index
from pathlib import Path

import networkx as nx

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ..receipts import matches
from ..row_02.defect_comparison.particle_catalogue.screen_geometry import screen_coordinates
from ..row_04.phase_domain import APERTURE_SHA256, HERE, enrolled_hexagons, require
from .finite_pulse import STEP, edge, prepare, sides

OUT = Path(__file__).with_name("spatial-carrier.json")
HOME, DONOR = 1557806150, 1557806151
NEIGHBORS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
QUARTER = ((1, 0), (0, 1), (-1, 0), (0, -1))
MOMENTA = ((0, 0), (1, 0), (0, 1), (3, 0), (2, 0), (1, 1))
LAST_WAIT = 11


@dataclass
class ScreenChart:
    edges: tuple
    faces: dict
    charge_paths: tuple

    def interiors(self):
        """Positions with complete neighborhoods of radius 0, 1, ... in the screen chart."""
        interior = set(self.faces)
        radii = [interior]
        while interior:
            interior = {(u, v) for u, v in interior if all((u + a, v + b) in interior for a, b in NEIGHBORS)}
            radii.append(interior)
        return radii


def camera_charts():
    data = (HERE / "phase-aperture.json").read_bytes()
    require(sha256(data).hexdigest() == APERTURE_SHA256, "Different released electric camera")
    camera = json.loads(data)
    manifest = HERE.parents[1] / "runs" / camera["run"] / "manifest.json"
    require(sha256(manifest.read_bytes()).hexdigest() == camera["manifest_sha256"], "Different source manifest")
    owners = [p for p, _ in camera["sites"]]
    coords = {p: tuple(map(int, row)) for p, row in zip(owners, screen_coordinates("l202", owners), strict=True)}
    require(len(set(coords.values())) == len(owners) and all(sum(v) == 3 * 2**16 for v in coords.values()),
            "Screen centroid address is ambiguous or outside the Level 202 ancestor triangle")
    allowed_steps = {(2, -1, -1), (-1, 2, -1), (-1, -1, 2)}
    headings = Counter()
    for a, b, *_ in camera["gateways"]:
        d = tuple(y-x for x, y in zip(coords[a], coords[b], strict=True))
        require(d in allowed_steps or tuple(-x for x in d) in allowed_steps, "Nonadjacent gateway addresses")
        headings[d] += 1
    require(len(headings) == 6, "The camera does not sample the six directed gateway offsets")
    origin = coords[camera["center"]]
    charts = {}
    groups = {"archived_enrollment": [g for g in camera["gateways"] if g[2] is not None],
              "all_gateway_rebooking": camera["gateways"]}
    # Keep one pre-birth preparation. The three boundary leaves lie off every face in both bookings.
    logged = nx.from_edgelist([g[:2] for g in groups["archived_enrollment"]])
    physical = nx.from_edgelist([g[:2] for g in camera["gateways"]])
    paths = nx.single_source_shortest_path(logged, HOME)
    leaves = sorted((p for p in paths if physical.degree(p) == 1 and p not in (HOME, DONOR)),
                    key=lambda p: (len(paths[p]), p))
    require(len(leaves) >= 3, "Missing three charge references on common enrolled paths")
    charge_paths = tuple(tuple(paths[p]) for p in leaves[:3])
    for name, records in groups.items():
        edges = tuple(sorted((a, b) for a, b, *_ in records))
        graph = nx.from_edgelist(edges)
        faces = {}
        for face in enrolled_hexagons(graph.adj):
            # Every face centre has integer barycentric weights divisible by three.
            total = [sum(coords[p][j] for p in face) for j in range(3)]
            require(all(t % 18 == 0 for t in total), "The face is off the independently addressed lattice")
            u, v = (total[j]//18 - origin[j]//3 for j in (0, 1))
            require((u, v) not in faces, "Two native faces share the same screen center")
            area = sum(coords[p][0] * coords[q][1] - coords[q][0] * coords[p][1] for p, q in sides(face))
            require(abs(area) == 18, "Unexpected oriented screen face area")
            faces[u, v] = face if area > 0 else (face[0], *reversed(face[1:]))
        # Cross-check every translation and every absence against intersections of native rim seams.
        incident = {}
        for key, face in faces.items():
            for a, b in sides(face):
                incident.setdefault(edge(a, b), []).append((key, 1 if a < b else -1))
        require(all(len(s) == 1 or (len(s) == 2 and s[0][1] == -s[1][1]) for s in incident.values()),
                "Face orientations disagree at a shared rim")
        for (u, v), face in faces.items():
            measured = {key for a, b in sides(face) for key, _ in incident[edge(a, b)]} - {(u, v)}
            expected = {(u+du, v+dv) for du, dv in NEIGHBORS} & faces.keys()
            require(measured == expected, "Translated chart predicts the wrong physical neighbors")
        charts[name] = ScreenChart(edges, faces, charge_paths)
    return camera, charts


def source(chart):
    """Prepare a matched parked stock and a return route to each addressed face."""
    graph = nx.from_edgelist(chart.edges)
    paths = nx.single_source_shortest_path(graph, HOME)
    references = [r[-1] for r in chart.charge_paths]
    flux = Counter()
    for route in chart.charge_paths:
        path = (*reversed(route), DONOR)
        for a, b in zip(path, path[1:]):
            flux[edge(a, b)] += 1 if a < b else -1
    terms = [t for t in repair_terms(0, 6, flux[edge(HOME, DONOR)]) if t.flux - t.prior_flux == -3]
    require({(t.left, t.right) for t in terms} == {(5, 4)} and len({t.collar for t in terms}) == 2
            and sum(t.amplitude**2 for t in terms) == Fraction(1, 2), "Wrong sharp source branch")
    parked, stocks = prepare(chart.edges, chart.faces.values(), flux, references, DONOR, HOME, ())
    require(parked.divergence() == {p: CHARGE_THIRDS[s] for p, s in stocks.items()},
            "Unbalanced parked reference")
    routes = {}
    for key, ring in chart.faces.items():
        start = min(ring, key=lambda p: (len(paths[p]), p))
        approach = paths[start]
        require(set(references).isdisjoint(set(ring) | set(approach)), "Route crosses a reference")
        k = ring.index(start)
        routes[key] = (approach, ring[k:] + ring[:k])
    return parked, stocks, routes, references


def prepare_wave(chart, parked, parked_stocks, routes, weights):
    """Write all nonzero signed face weights with the same returning charged stock."""
    field = deepcopy(parked)
    stocks = parked_stocks.copy()
    expected = Counter()
    for key, weight in weights.items():
        weight = index(weight)
        if not weight:
            continue
        approach, ring = routes[key]
        if weight < 0:
            ring = (ring[0], *reversed(ring[1:]))
        for a, b in sides(ring):
            expected[edge(a, b)] += abs(weight) * (3 if a < b else -3)
        tour = approach + list((*ring[1:], ring[0])) * abs(weight) + list(reversed(approach[:-1]))
        for a, b in zip(tour, tour[1:]):
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            stocks[a], stocks[b] = term.left, term.right
            field.apply_term(a, b, term)
    require(stocks == parked_stocks and field.divergence() == parked.divergence(),
            "Signed source bookings failed to restore stationary matter")
    require(all(field.read(*seam) - parked.read(*seam) == expected[seam] for seam in chart.edges),
            "Prepared seam contrast disagrees with the addressed face currents")
    return field


def magnetic_records(field, chart, waits, initial=None):
    """Integrate six signed electric readings at each wait, before opening the next face step."""
    rims = [sides(face) for face in chart.faces.values()]
    values = [Fraction(0)] * len(rims) if initial is None else list(initial)
    require(len(values) == len(rims), "Incomplete initial set of magnetic readings")
    for _ in range(waits):
        values = [v - STEP*sum(field.read(a, b) for a, b in rim) for v, rim in zip(values, rims, strict=True)]
        field.step(STEP)
        require(all(field._magnetic[face] == v for face, v in zip(chart.faces.values(), values, strict=True)),
                "Integrated electric readings disagree with the native face records")
        yield values


def compare(chart, mode, parked, stocks, routes, blank, interiors):
    p, q = mode
    weights = {uv: QUARTER[(p*uv[0] + q*uv[1]) % 4] for uv in chart.faces}
    # A translated oriented hexagon meets six oppositely oriented rims.
    eigenvalue = 6 - sum(QUARTER[(p*a + q*b) % 4][0] for a, b in NEIGHBORS)
    response = []
    previous, current = 0, -eigenvalue
    for _ in range(len(blank)):
        response.append(current)
        previous, current = current, (2 - STEP**2 * eigenvalue)*current - previous
    mismatches = [set() for _ in blank]
    witness = None
    for component in (0, 1):
        coefficients = {uv: weight[component] for uv, weight in weights.items()}
        field = prepare_wave(chart, parked, stocks, routes, coefficients)
        for t, (on, off, scalar) in enumerate(zip(magnetic_records(field, chart, len(blank)), blank, response, strict=True)):
            for uv, value, base in zip(chart.faces, on, off, strict=True):
                expected = scalar * coefficients[uv]
                if value - base != expected:
                    mismatches[t].add(uv)
                    if witness is None:
                        witness = {"update": t+1, "center_uv": list(uv), "quadrature": component,
                                   "predicted": str(expected), "observed": str(value-base)}
    for t, missed in enumerate(mismatches, 1):
        guarded = interiors[t] if t < len(interiors) else set()
        require(missed.isdisjoint(guarded), "Native interior wave records contradict the translation prediction")
    return {"phase_quarter_turns": list(mode), "curl_eigenvalue": eigenvalue,
            "predicted_response_per_unit_weight": list(map(str, response)),
            "disagreements_on_all_faces_at_successive_updates": list(map(len, mismatches)),
            "first_failed_extension_outside_guard": witness}


def result():
    camera, charts = camera_charts()
    event, = [g for g in camera["gateways"] if tuple(g[:2]) == (HOME, DONOR)]
    require(event[2:] == [49, 24, 18, -3], "Source differs from the release")
    output = {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
              "source": event, "barycentric_sum": 3*2**16, "owners": len(camera["sites"]),
              "axial_basis": [[3, 0, -3], [0, 3, -3]], "field_step": str(STEP),
              "chart_momentum_unit": "quarter turn per primitive face-center translation", "charts": {}}
    for name, chart in charts.items():
        parked, stocks, routes, refs = source(chart)
        blank = list(magnetic_records(deepcopy(parked), chart, LAST_WAIT))
        interiors = chart.interiors()
        output["charts"][name] = {
            "seams": len(chart.edges), "faces": len(chart.faces), "reference_stations": refs,
            "interior_counts_by_radius": [len(s) for s in interiors],
            "experiments": [compare(chart, mode, parked, stocks, routes, blank, interiors) for mode in MOMENTA]}
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        require(matches(OUT, record), "Spatial transfer readings differ")
        print("Verified the enrolled and rebooked screen translations and all native held wave readings.")
    else:
        print(json.dumps(record, indent=2))
