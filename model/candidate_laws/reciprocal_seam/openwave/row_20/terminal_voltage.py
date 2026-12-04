"""Read the voltage of a booked charge on the six catalogue-selected Level 202 charts."""

import argparse
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from math import exp
from pathlib import Path
import random

import networkx as nx

from ...electric import CHARGE_THIRDS, ElectricField, SHARP_STOCKS, repair_terms, swap_term
from ..receipts import matches
from ..row_04.catalogue_phase import CATALOGUES, INPUT_HASH, INPUTS, RUNS, TAGS, verify_terminal
from ..row_04.phase_domain import enrolled_hexagons, require
from .voltage import calibrate
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP


HERE = Path(__file__).resolve().parent
TRIALS = 4096
SEED = 200612
WAITS = (0, 1, 3, 8)


def sample_path(neighbors, start, end, rng):
    """Keep the loop-erased path of a simple random walk stopped at the other station."""
    path = [start]
    position = {start: 0}
    while path[-1] != end:
        q = rng.choice(neighbors[path[-1]])
        if q in position:
            while path[-1] != q:
                del position[path.pop()]
        else:
            position[q] = len(path)
            path.append(q)
    return path


def launch_probabilities(graph, receiver, source, partner, calibration):
    """Uniform-tree probabilities for the two adjacent, oriented delivery contacts."""
    first = calibrate(graph, receiver, source)
    aa = first[receiver] - first[source]
    ab = first[source] - first[partner]
    bb = calibration[source] - calibration[partner] - ab
    require(calibration[receiver] - calibration[source] == aa + ab, "Failed transfer reciprocity")
    # The mixed derivative of the spanning-tree polynomial counts trees
    # containing both edges. Their presence forces the two-hop terminal
    # path. The path mean then fixes the probability of reading one edge.
    both = aa * bb - ab**2
    one = calibration[receiver] - calibration[partner] - 2 * both
    probabilities = (1 - one - both, one, both)
    require(all(0 <= p <= 1 for p in probabilities), "Invalid path probabilities")
    return probabilities


def prepare(graph, faces, case, record, calibration):
    a, b, receiver = record["source_partner_receiver"]
    source, partner = case["terminals"][:2]
    first, second = (t["material"][4 + t["material"][3]] & 3 for t in (source, partner))
    initial = dict.fromkeys(graph, WEAK_UP)
    initial[a], initial[b] = SHARP_STOCKS[first], SHARP_STOCKS[second]
    initial[receiver] = record["compatible_spectator_labels"][0]
    # The common initial field supplies the charge of the double, the observed
    # receiver sector and enough held colour thirds to balance this component.
    needed = -sum(CHARGE_THIRDS[s] for s in initial.values())
    tree = list(nx.bfs_edges(graph, a, sort_neighbors=sorted))
    refs = [q for _, q in tree if q not in (b, receiver)][:needed]
    require(len(refs) == needed and needed in (2, 3), "Unexpected charge reference")
    for q in refs:
        initial[q] = 1
    for p, q, rank, *_ in case["gateways"]:
        if rank is not None and rank <= record["formation_rank"] and p in graph and {p, q} != {a, b}:
            terms = repair_terms(initial[p], initial[q])
            require(len(terms) == 1 and terms[0].collar is None, "A material service can preempt this birth")
    charge = {p: CHARGE_THIRDS[s] for p, s in initial.items()}
    flux = {}
    for parent, q in reversed(tree):
        flux[q, parent] = charge[q]
        charge[parent] += charge[q]
    require(charge[a] == 0, "Unbalanced component")
    reference = ElectricField(graph.edges, flux, faces=faces)
    terms = repair_terms(initial[a], initial[b], reference.read(a, b))
    require(any(t.flux - t.prior_flux == record["archived_primary_outward_thirds"] for t in terms),
            "Archived sharp birth outside prepared columns")
    fields = {}
    readings = {}
    source_electric, receiver_electric = (case["terminals"][i]["electric"] for i in (0, 2))
    archive_links = [[e[e[7]], e[3], e[4]] for e in (source_electric, receiver_electric)]
    for tag, name in ((WEAK_UP, "upper"), (WEAK_DOWN, "lower")):
        branches = [t for t in terms if t.left == tag]
        require(sum(t.amplitude**2 for t in branches) == Fraction(1, 2)
                and len({(t.left, t.right, t.flux) for t in branches}) == 1, "Unequal sharp heralds")
        term = branches[0]
        born = ElectricField(graph.edges, flux, faces=faces)
        born.apply_term(a, b, term)
        outward = deepcopy(born)
        delivery = swap_term(term.left, initial[receiver], outward.read(a, receiver))
        outward.apply_term(a, receiver, delivery)
        stocks = initial.copy()
        stocks[a], stocks[b], stocks[receiver] = delivery.left, term.right, delivery.right
        require(outward.divergence() == {p: CHARGE_THIRDS[s] for p, s in stocks.items()},
                "Inconsistent prepared charge sector")
        # A matched idle copy completes the native terminal return before any
        # field tick. The free-wait experiment keeps its own outward copy.
        returned = deepcopy(outward)
        inverse = swap_term(stocks[a], stocks[receiver], returned.read(a, receiver))
        returned.apply_term(a, receiver, inverse)
        require((inverse.left, inverse.right) == (term.left, initial[receiver])
                and all(returned.read(p, q) == born.read(p, q) for p, q in graph.edges)
                and returned._magnetic == born._magnetic, "Idle return misses the complete birth record")
        cuts = (born, outward, returned)
        local = [[field.read(p, q) for field in cuts] for p, q in ((a, receiver), (receiver, a))]
        meter = [sum((calibration[p] - calibration[q]) * field.read(p, q) for p, q in graph.edges)
                 for field in cuts]
        readings[name] = {"source_link_thirds": list(map(str, local[0])),
                          "receiver_link_thirds": list(map(str, local[1])),
                          "receiver_minus_partner_voltage_thirds": list(map(str, meter))}
        fields[tag] = outward
    sharp = {CHARGE_THIRDS[WEAK_UP]: "upper", CHARGE_THIRDS[WEAK_DOWN]: "lower"}[source_electric[6]]
    for key, archive in zip(("source_link_thirds", "receiver_link_thirds"), archive_links, strict=True):
        trial = list(map(Fraction, readings[sharp][key]))
        require([v - trial[0] for v in trial] == [v - archive[0] for v in archive],
                "Sharp idle link changes disagree with the archived outward and return cuts")
    contrast = [Fraction(u) - Fraction(l) for u, l in zip(
        readings["upper"]["receiver_minus_partner_voltage_thirds"],
        readings["lower"]["receiver_minus_partner_voltage_thirds"], strict=True)]
    original = 3 * (calibration[a] - calibration[b])
    delivered = 3 * (calibration[receiver] - calibration[b])
    require(contrast == [original, delivered, original], "Native booking misses its voltage forecast")
    control = {"sharp_herald_at_source_in_archive_idle_cohort": sharp,
               "archive_source_link_thirds": archive_links[0], "archive_receiver_link_thirds": archive_links[1],
               "prepared_sharp_copies": readings, "upper_minus_lower_voltage_thirds": list(map(str, contrast))}
    return fields[WEAK_UP], fields[WEAK_DOWN], refs, control


def compare(case, rng):
    run, tag = case["run"], case["tag"]
    raw = (CATALOGUES / (run + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == case["catalogue_sha256"], "Wrong source catalogue")
    catalog = json.loads(raw)
    entry = catalog["weak_branches"][tag]["representative"]
    record = verify_terminal(case, entry, int(catalog["address_base"]))
    a, b, receiver = record["source_partner_receiver"]
    graph = nx.Graph()
    graph.add_edges_from((p, q) for p, q, rank, *_ in case["gateways"] if rank is not None)
    graph = graph.subgraph(nx.node_connected_component(graph, a))
    require(b in graph[a] and receiver in graph[a], "Catalogue booking leaves component")
    neighbors = {p: tuple(sorted(graph[p])) for p in graph}
    faces = enrolled_hexagons(neighbors)
    phi = calibrate(graph, receiver, b)
    # This forecast uses only topology, receiver locations and the native unit.
    forecast = 3 * (phi[receiver] - phi[b])
    probabilities = launch_probabilities(graph, receiver, a, b, phi)
    upper, lower, refs, booking = prepare(graph, faces, case, record, phi)
    edges = sorted(tuple(sorted(edge)) for edge in graph.edges)
    weights = [phi[p] - phi[q] for p, q in edges]
    reads = []
    bins = {}
    for tick in range(max(WAITS) + 1):
        if tick in WAITS:
            contrast = [upper.read(p, q) - lower.read(p, q) for p, q in edges]
            voltage = sum(w * e for w, e in zip(weights, contrast, strict=True))
            require(voltage == forecast, "Field-only meter misses held charge forecast")
            direct = sum(upper.read(p, q) - lower.read(p, q) for p, q in ((receiver, a), (a, b)))
            reads.append({"tick": tick, "voltage_thirds": str(voltage), "direct_path_thirds": str(direct)})
            if tick == 0:
                # The path is sampled without access to the herald, charge or flux.
                oriented = dict(zip(edges, contrast, strict=True))
                oriented.update({(q, p): -x for (p, q), x in zip(edges, contrast, strict=True)})
                for _ in range(TRIALS):
                    path = sample_path(neighbors, receiver, b, rng)
                    value = sum(oriented[p, q] for p, q in zip(path, path[1:]))
                    require(value in (0, 3, 6), "Unexpected launch path reading")
                    bins[int(value)] = bins.get(int(value), 0) + 1
        if tick < max(WAITS):
            upper.step()
            lower.step()
    mean = Fraction(sum(x * n for x, n in bins.items()), TRIALS)
    require(abs(mean - forecast) <= Fraction(1, 5), "Independent path bank misses the voltage")
    require(all(abs(Fraction(bins.get(x, 0), TRIALS) - p) <= Fraction(1, 25)
                for x, p in zip((0, 3, 6), probabilities, strict=True)), "Path frequencies miss the tree forecast")
    return {"run": run, "manifest_sha256": catalog["native_manifest_sha256"], "tag": tag,
            "source_partner_receiver": [a, b, receiver], "formation_rank": record["formation_rank"],
            "component_sites": len(graph), "enrolled_seams": len(edges), "open_faces": len(faces),
            "prepared_colour_references": refs, "receiver_stock": record["compatible_spectator_labels"][0],
            "booking_control": booking, "charge_forecast_thirds": str(forecast), "field_reads": reads,
            "path_probability_by_thirds": {str(x): str(p) for x, p in zip((0, 3, 6), probabilities, strict=True)},
            "sampled_path_counts_by_thirds": {str(x): bins.get(x, 0) for x in (0, 3, 6)},
            "sampled_mean_thirds": str(mean)}


def result():
    raw = INPUTS.read_bytes()
    require(sha256(raw).hexdigest() == INPUT_HASH, "Wrong public terminal inputs")
    cases = json.loads(raw)
    require([(c["run"], c["tag"]) for c in cases] == [(r, t) for r in RUNS for t in TAGS],
            "Incomplete catalogue selection")
    tail = 2 * len(cases) * (exp(-2 * TRIALS * (.2 / 6)**2) + 3 * exp(-2 * TRIALS * (.04)**2))
    require(tail < .01, "Invalid simultaneous bound")
    rng = random.Random(SEED)
    return {"inputs_sha256": INPUT_HASH, "seed": SEED, "paths_per_release": TRIALS,
            "booking_control_cuts": ["before_booking", "outward_swap", "immediate_inverse"],
            "field_read_clock": "Free updates after the outward swap on a prepared copy with the return parked",
            "simultaneous_99_percent_half_width_thirds": "1/5", "frequency_half_width": "1/25",
            "cases": [compare(case, rng) for case in cases]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "terminal-voltage.json", data), "Different terminal voltages")
        print("Verified the voltage forecast on six terminal deliveries and their independent path banks.")
    else:
        print(json.dumps(data, indent=2))
