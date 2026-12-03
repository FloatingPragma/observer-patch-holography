"""Read the longitudinal potential on enrolled-hop shells of a native charged birth."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_UP
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, require
from .voltage import grounded_potential


HERE = Path(__file__).resolve().parent
CAMERA = HERE.parent / "row_04/phase-aperture.json"
FIT_HOPS = (4, 8)
REPORT_SCALE = 10**6


def native_source(camera):
    rings = dict(camera["sites"])
    strict = [g for g in camera["gateways"] if g[2] is not None and g[3] >> 4 == 1]
    gateway = min(strict, key=lambda g: (max(rings[g[0]], rings[g[1]]), g[0], g[1]))
    a, b, _, left, right, outward = gateway
    stocks = (SHARP_STOCKS[left & 3], SHARP_STOCKS[right & 3])
    terms = [t for t in repair_terms(*stocks) if t.flux - t.prior_flux == outward]
    require(sum(t.amplitude**2 for t in terms) == Fraction(1, 2), "Wrong sharp birth probability")
    material, = {(t.left, t.right) for t in terms}
    charges = tuple(CHARGE_THIRDS[i] for i in material)
    require(sorted(charges) == [-3, 0], "Birth is missing its charged and neutral stocks")
    return gateway, stocks, (a, b)[charges.index(-3)]


def source_component(camera, radius, source):
    rings = {p: d for p, d in camera["sites"] if d <= radius}
    graph = nx.Graph()
    graph.add_nodes_from(rings)
    graph.add_edges_from((a, b) for a, b, rank, *_ in camera["gateways"]
                         if rank is not None and a in rings and b in rings)
    component = graph.subgraph(nx.node_connected_component(graph, source))
    distances = nx.single_source_shortest_path_length(component, source)
    nearest_boundary = min(d for p, d in distances.items() if rings[p] == radius)
    return component, distances, nearest_boundary


def prepare_portfolio(gateway, stocks, source, graph, references):
    """Return mean enclosed charges and signed seam readings on the same sharp copies."""
    a, b, _, _, _, outward = gateway
    double = (a, b)[stocks.index(DOUBLE)]
    parent = {child: site for site, child in nx.bfs_edges(graph, double, sort_neighbors=sorted)}
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    total = defaultdict(int)
    seam_total = dict.fromkeys(edges, 0)
    copies = len(references)
    require(copies >= 3, "Reference shell needs three distinct stations")
    for start in range(copies):
        refs = [references[(start + k) % copies] for k in range(3)]
        # Every spectator outside the three positive references is a neutral
        # upper single. Only the double-vacancy birth can fire in any order.
        material = dict.fromkeys(graph, WEAK_UP)
        material.update(zip((a, b), stocks, strict=True))
        material.update(zip(refs, (1, 2, 3), strict=True))
        eligible = [(p, q) for p, q in edges if {material[p], material[q]} == {VACANT, DOUBLE}]
        require(eligible == [(a, b)], "A spectator can preempt this charged birth")
        initial = defaultdict(int)
        for ref in refs:
            p = ref
            while p != double:
                q = parent[p]
                initial[tuple(sorted((p, q)))] += 1 if p < q else -1
                p = q
        field = ElectricField(edges, initial)
        prior = field.read(a, b)
        terms = [t for t in repair_terms(*stocks, prior) if t.flux - prior == outward]
        require(len({t.flux for t in terms}) == 1, "Collar changes the sharp field outcome")
        field.apply_term(a, b, terms[0])
        material[a], material[b] = terms[0].left, terms[0].right
        charges = {p: q for p, q in field.divergence().items() if q}
        observed = {p: CHARGE_THIRDS[stock] for p, stock in material.items() if CHARGE_THIRDS[stock]}
        require(charges == observed == {source: -3, **dict.fromkeys(refs, 1)}, "Unbalanced sharp source or references")
        for p, charge in charges.items():
            total[p] += charge
        for p, q in edges:
            seam_total[p, q] += field.read(p, q)
    # Charge units are e. Each distinct colour stock supplies one third of that unit.
    return ({p: Fraction(q, 3 * copies) for p, q in total.items()},
            {e: Fraction(value, 3 * copies) for e, value in seam_total.items()})


def inverse_fit(means, hop):
    first, second = FIT_HOPS
    weight = (Fraction(1, hop) - Fraction(1, first)) / (Fraction(1, second) - Fraction(1, first))
    return means[first] + weight * (means[second] - means[first])


def three_shell_meter(graph, ground, shells, hops):
    """Calibrate a field reader with zero response to every offset and inverse-hop amplitude."""
    first, middle, last = hops
    alpha = ((Fraction(1, middle) - Fraction(1, last))
             / (Fraction(1, first) - Fraction(1, last)))
    coefficients = (-alpha, Fraction(1), alpha - 1)
    injection = {p: coefficient / len(shells[hop]) for hop, coefficient in zip(hops, coefficients, strict=True)
                 for p in shells[hop]}
    psi = grounded_potential(graph, ground, injection)
    weights = {(p, q): psi[p] - psi[q] for p, q in map(sorted, graph.edges)}
    return coefficients, weights


def panel(camera, gateway, stocks, source, radius, reference_hop):
    graph, distance, boundary = source_component(camera, radius, source)
    require(FIT_HOPS[1] < reference_hop < boundary, "A fit or reference reaches the camera boundary")
    shells = defaultdict(list)
    for p in sorted(distance):
        shells[distance[p]].append(p)
    references = shells[reference_hop]
    held = range(FIT_HOPS[1] + 1, reference_hop)
    if len(held) >= 3:
        hops = (held[0], held[len(held) // 2], held[-1])
        coefficients, weights = three_shell_meter(graph, source, shells, hops)
    charge, measured_field = prepare_portfolio(gateway, stocks, source, graph, references)
    require(charge == {source: -1, **dict.fromkeys(references, Fraction(1, len(references)))},
            "Unequal reference weights in the prepared mixture")
    voltage = grounded_potential(graph, source, charge)
    means = {hop: sum(voltage[p] for p in sites) / len(sites) for hop, sites in shells.items()}
    readings = []
    for hop in sorted(shells):
        values = [voltage[p] for p in shells[hop]]
        row = {"hop": hop, "stations": len(values), "mean": round(REPORT_SCALE * means[hop]),
               "minimum": round(REPORT_SCALE * min(values)), "maximum": round(REPORT_SCALE * max(values))}
        if FIT_HOPS[1] < hop < reference_hop:
            predicted = inverse_fit(means, hop)
            row["inverse_prediction"] = round(REPORT_SCALE * predicted)
            row["observed_minus_prediction"] = round(REPORT_SCALE * (means[hop] - predicted))
        readings.append(row)
    record = {"camera_radius": radius, "component_sites": len(distance), "enrolled_seams": graph.number_of_edges(),
              "first_camera_boundary_hop": boundary, "reference_hop": reference_hop,
              "reference_sites": references, "shells": readings}
    if len(held) >= 3:
        field_read = sum(weight * measured_field[e] for e, weight in weights.items())
        contrast = sum(c * means[hop] for c, hop in zip(coefficients, hops, strict=True))
        require(field_read == contrast, "Shell voltages disagree with the direct signed seam comparison")
        # If every shell misses A+B/r by at most epsilon, its contrast is
        # bounded by epsilon times the sum of absolute coefficients (= 2).
        record["held_shape_test"] = {"hops": list(hops), "signed_shell_weights": list(map(str, coefficients)),
                                     "exact_field_contrast": str(field_read),
                                     "any_inverse_hop_max_error_at_least": str(abs(field_read) / 2)}
    return record


def result():
    raw = CAMERA.read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different Level 202 camera")
    camera = json.loads(raw)
    gateway, stocks, source = native_source(camera)
    return {"aperture_sha256": APERTURE_SHA256, "source_gateway": gateway, "charged_source": source,
            "voltage_reference": "zero at the charged source", "voltage_reporting_scale": REPORT_SCALE,
            "arithmetic": "exact rational potentials, shell statistics and inverse-hop predictions",
            "fit_hops": list(FIT_HOPS),
            "panels": [panel(camera, gateway, stocks, source, r, k) for r, k in ((24, 18), (24, 10), (16, 10))]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "camera-shells.json", data), "Different charged shell comparison")
        print("Verified the native charge, every Green voltage shell and the held inverse-hop predictions.")
    else:
        print(json.dumps(data, indent=2))
