"""Delayed exchange and independent charge readings on the sharp electric release."""

import argparse
from collections import Counter
from hashlib import sha256
import json

import numpy as np

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN
from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from ..row_09.flux_daughter import HASHES, scan_sphere
from . import catalogue_phase as catalogue
from .phase_domain import enrolled_hexagons, require


HERE = catalogue.HERE
RECEIPT = HERE / "persistence-apparatus.json"
DELAYS = (0, 1, 4, 16)


def labels(load, thirds):
    """All seven-port labels consistent with the two calibrated sharp meters."""
    stocks = [k for k, (n, q) in enumerate(zip(LOADS, CHARGE_THIRDS, strict=True))
              if (n, q) == (load, thirds)]
    require(bool(stocks), "No material label has the observed load and charge")
    return stocks


def receiver_read(load, receiver_charge, source_outward_impulse):
    """The receiver subtracts the source's measured reciprocal impulse."""
    q = receiver_charge - source_outward_impulse
    labels(load, q)
    return (load, q)


def active_field(edges):
    neighbors = {}
    for a, b in edges:
        neighbors.setdefault(a, set()).add(b)
        neighbors.setdefault(b, set()).add(a)
    faces = enrolled_hexagons(neighbors)
    require(bool(faces), "The release has no enrolled curl faces")
    return ElectricField(edges, edges, faces=faces)


def appointment(field, source, receiver, source_stock, receiver_stock, receiver_reference,
                *, command):
    """Read the receiver during one terminal exchange or a matched idle appointment."""
    prior = field.read(source, receiver)
    cut_before = field.enclosed([receiver])
    receiver_charge = CHARGE_THIRDS[receiver_stock]
    require(receiver_reference + cut_before == receiver_charge, "Receiver reference disagrees before booking")
    if command:
        outward = swap_term(source_stock, receiver_stock, prior)
        field.apply_term(source, receiver, outward)
        received = outward.right
    else:
        received = receiver_stock
    outward_impulse = field.read(source, receiver) - prior
    # The closed cut sums all enrolled fluxes oriented by the receiving station.
    # Its preparation reference is recorded before primary settlement.
    q_cut = receiver_reference + field.enclosed([receiver])
    load = LOADS[received]
    read = receiver_read(load, receiver_charge, outward_impulse)
    require(read == (load, q_cut), "Link impulse and receiver cut disagree")
    if command:
        backward = swap_term(outward.left, outward.right, outward.flux)
        field.apply_term(source, receiver, backward)
        require((backward.left, backward.right, field.read(source, receiver))
                == (source_stock, receiver_stock, prior), "Incomplete terminal return")
    return read


def calibration():
    """Test the same decoder before using any archive, including equal-charge aliases."""
    counts = Counter()
    for source in range(len(LOADS)):
        for receiver in range(len(LOADS)):
            field = ElectricField([(0, 1)], {(0, 1): 7})
            reference = CHARGE_THIRDS[receiver] - field.enclosed([1])
            read = appointment(field, 0, 1, source, receiver, reference, command=True)
            require(read == (LOADS[source], CHARGE_THIRDS[source]), "Wrong sharp calibration")
            counts["ordered_port_pairs"] += 1
            counts["negative_single"] += int(read == (1, -3))
            counts["negative_double"] += int(read == (2, -3))
    require(labels(1, -3) == [WEAK_DOWN], "Charged detector has an unresolved label")
    return dict(counts)


def planted_controls():
    """Keep the incoming electric measurements fixed and change the material at the source."""
    face = tuple(range(6))
    edges = list(zip(face, face[1:] + face[:1], strict=True))
    # Three colour references each send one third towards owner 0. The vacant
    # source needs a fixed external charge to hold the same incoming cut.
    initial = {(3, 4): 1, (4, 5): 2, (5, 0): 3}
    external = {VACANT: -3, DOUBLE: 0, WEAK_DOWN: 0}
    incoming, results = {}, {}
    for stock, name in ((VACANT, "field_only"), (DOUBLE, "unrepaired_double"),
                        (WEAK_DOWN, "installed_charged_single")):
        field = ElectricField(edges, initial, faces=[face])
        initial_route = field.read(0, 1)
        receiver_reference = CHARGE_THIRDS[VACANT] - field.enclosed([1])
        require(receiver_reference == 0, "Receiver has an external charge offset")
        # Withhold material service until the booking in all three preparations.
        field.step()
        material = (stock, VACANT, VACANT, 1, 2, 3)
        charges = [CHARGE_THIRDS[label] for label in material]
        charges[0] += external[stock]
        require([field.enclosed([p]) for p in face] == charges
                and field.read(0, 1) != initial_route, "Different incoming field or charge reference")
        incoming[name] = {"source_cut_thirds": int(field.enclosed([0])),
                          "external_source_charge_thirds": external[stock],
                          "receiver_reference_thirds": int(receiver_reference),
                          "booking_seam_thirds": str(field.read(0, 1))}
        sham = appointment(field, 0, 1, stock, VACANT, receiver_reference, command=False)
        require(sham == (0, 0), "Occupied control receiver")
        results[name] = appointment(field, 0, 1, stock, VACANT, receiver_reference, command=True)
    require((results["field_only"], results["unrepaired_double"], results["installed_charged_single"])
            == ((0, 0), (2, -3), (1, -3)),
            "The planted receiver controls lost their distinct readings")
    return {"free_field_updates": 1, "incoming": incoming,
            "field_only_source_cut_thirds": incoming["field_only"]["source_cut_thirds"],
            **{name + "_receiver_load_charge": list(map(int, read)) for name, read in results.items()}}


def measure(edges, routes):
    """Run each command and sham on fresh copies at the named release delay."""
    field = active_field(edges)
    previous = dict(edges)
    delays = []
    for tick in range(max(DELAYS) + 1):
        if tick:
            field.step()
        current = {edge: field.read(*edge) for edge in edges}
        changed = sum(current[edge] != previous[edge] for edge in edges)
        previous = current
        if tick not in DELAYS:
            continue
        if tick:
            require(changed > 0, "The claimed wait has no independent field motion")
        counts = Counter()
        visits = set()
        for donor, receiver, source_load, source_q, initial_r, load_r, q_r in routes:
            require((donor, receiver) not in visits, "Duplicate directed appointment")
            visits.add((donor, receiver))
            reads = set()
            for source in labels(source_load, source_q):
                for resident in labels(load_r, q_r):
                    sham, challenge = (appointment(field, donor, receiver, source, resident,
                                                   initial_r, command=command) for command in (False, True))
                    reads.add((sham, challenge))
            require(len(reads) == 1, "The receiver depends on an unrecorded stock label")
            sham, challenge = reads.pop()
            require((sham, challenge) == ((load_r, q_r), (source_load, source_q)),
                    "Delayed receiver failed its independently calibrated sharp read")
            before, after = sham == (1, -3), challenge == (1, -3)
            outcome = {(False, True): "new_charged_single",
                       (False, False): "dark_both",
                       (True, True): "indistinguishable_charged_resident",
                       (True, False): "charged_resident_displaced"}[before, after]
            counts[outcome] += 1
            counts["sham_dark_with_changed_route_flux"] += int(
                not before and field.read(donor, receiver)
                != (edges[donor, receiver] if donor < receiver else -edges[receiver, donor]))
        delays.append({"tick": tick, "seams_changed_in_last_update": changed, "routes": dict(sorted(counts.items()))})
    return delays


def exchanged_quiet_services(m, e, graph, routes, edges):
    """Keep every sharp gate and birth. Exchange both stocks at quiet 1,1 services."""
    stocks = [labels(int(row[0]), int(q))[0] for row, q in zip(m, e[:, 5], strict=True)]
    ranks = m[:, 8:14].copy().view("<u2")
    order = sorted((int(ranks[a, j]), a, int(b), j)
                   for a, peers in enumerate(graph) for j, b in enumerate(peers)
                   if a < b and ranks[a, j])
    control_edges = {}
    exchanges = 0
    for _, a, b, j in order:
        word = int(m[a, 4 + j])
        left, right = stocks[a], stocks[b]
        require((LOADS[left], LOADS[right]) == (word & 3, (word >> 2) & 3),
                "Changed quiet rule altered a sharp load")
        if LOADS[left] == LOADS[right] == 1:
            term = swap_term(left, right)
            inferred = term.left, term.right, term.flux
            exchanges += 1
        else:
            # On sharp births the collar alternatives give the same matter and flux.
            sharp = {(term.left, term.right, term.flux) for term in repair_terms(left, right)
                     if term.flux == edges[a, b]}
            require(len(sharp) == 1, "The archived flux did not identify one sharp branch")
            inferred, = sharp
        stocks[a], stocks[b], control_edges[a, b] = inferred
    require(len(control_edges) == len(edges), "Changed quiet law skipped a service")
    source_outcomes = Counter()
    changed = []
    for a, r, load, q, ref, load_r, _ in routes:
        source_q, resident_q = CHARGE_THIRDS[stocks[a]], CHARGE_THIRDS[stocks[r]]
        require((LOADS[stocks[a]], LOADS[stocks[r]]) == (load, load_r), "Changed quiet law altered closure")
        source_outcomes[((q == -3), (source_q == -3))] += 1
        changed.append((a, r, load, source_q, ref, load_r, resident_q))
    return {"quiet_one_one_exchanges": exchanges,
            "charged_routes_still_charged_at_original_source": source_outcomes[True, True],
            "charged_routes_dark_at_original_source": source_outcomes[True, False],
            "neutral_routes_charged_at_original_source": source_outcomes[False, True],
            "neutral_routes_still_dark_at_original_source": source_outcomes[False, False],
            "delayed_readings": measure(control_edges, changed)}


def sphere():
    with np.load(HERE.parent / "row_09/flux-sphere.npz", allow_pickle=False) as archive:
        for name, digest in HASHES.items():
            require(sha256(archive[name].tobytes()).hexdigest() == digest, "Different sphere " + name)
        scan_sphere(archive)
        m, e, graph, reverse = (archive[key] for key in ("material", "electric", "neighbors", "reverse"))
    edges = {}
    routes = []
    born = Counter()
    later_reads = Counter()
    for site, row in enumerate(m):
        birth = int(row[3])
        if birth != 255:
            require(row[4 + birth] >> 4 == 1, "Formation slot is not strict")
            born[(int(row[1]), int(e[site, 6]))] += 1
        later = 0
        for slot in range(3):
            peer, back = int(graph[site, slot]), int(reverse[site, slot])
            decision = int(row[4 + slot]) >> 4
            if decision == 3:
                continue
            require(int(e[site, slot]) == -int(e[peer, back]), "Unpaired sharp link flux")
            if site < peer:
                edges[site, peer] = int(e[site, slot])
            if birth == 255 or slot == birth:
                continue
            # Use every other enrolled neighbor, including routes whose receiving
            # station is occupied and routes which were never booked in cut two.
            rank = int.from_bytes(row[8+2*slot:10+2*slot].tobytes(), "little")
            formation = int.from_bytes(row[8+2*birth:10+2*birth].tobytes(), "little")
            later += int(rank > formation)
            routes.append((site, peer, int(row[1]), int(e[site, 6]),
                           int(e[peer, 5]), int(m[peer, 1]), int(e[peer, 6])))
        if birth != 255:
            later_reads[later] += 1
    return {"raw_sha256": HASHES, "formed_charged_endpoints": born[1, -3],
            "formed_neutral_endpoints": born[1, 0], "enrolled_seams": len(edges),
            "endpoints_by_later_primary_contact_count": {str(n): k for n, k in sorted(later_reads.items())},
            "terminal_appointments": len(routes), "delayed_readings": measure(edges, routes),
            "quiet_exchange_control": exchanged_quiet_services(m, e, graph, routes, edges)}


def catalogue_cases():
    raw = catalogue.INPUTS.read_bytes()
    require(sha256(raw).hexdigest() == catalogue.INPUT_HASH, "Different catalogue source bytes")
    cases = json.loads(raw)
    require([(c["run"], c["tag"]) for c in cases] == [(r, t) for r in catalogue.RUNS for t in catalogue.TAGS],
            "Incomplete catalogue specimen set")
    results = []
    for case in cases:
        data = (catalogue.CATALOGUES / (case["run"] + ".json")).read_bytes()
        require(sha256(data).hexdigest() == case["catalogue_sha256"], "Different catalogue")
        index = json.loads(data)
        entry = index["weak_branches"][case["tag"]]["representative"]
        verified = catalogue.verify_terminal(case, entry, int(index["address_base"]))
        a, _, r = verified["source_partner_receiver"]
        source, _, resident = case["terminals"]
        route = (a, r, source["material"][1], source["electric"][6], resident["electric"][5],
                 resident["material"][1], resident["electric"][6])
        edges = {(left, right): flux for left, right, rank, _, _, flux in case["gateways"] if rank is not None}
        results.append({"run": case["run"], "terminal_selection_tag": case["tag"],
                        "source": a, "receiver": r, "sharp_source_load_charge": list(route[2:4]),
                        "settled_receiver_load_charge": list(route[5:]), "delayed_readings": measure(edges, [route])})
    return results


def result():
    return {"calibration": calibration(), "planted_controls": planted_controls(), "sphere": sphere(),
            "catalogue_inputs_sha256": catalogue.INPUT_HASH,
            "catalogue_replays": catalogue_cases()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = result()
    if args.verify:
        require(matches(RECEIPT, output), "Delayed apparatus differs from its receipt")
        print("Verified sphere and six catalogue delayed-recovery experiments.")
    else:
        print(json.dumps(output, indent=2))
