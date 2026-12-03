"""Blindly locate a released charge, then compare its enclosed flux and dressed signs."""

import argparse
from collections import Counter, deque
from dataclasses import replace
from fractions import Fraction
import json
import random

from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms, swap_term
from ...engine import observer_journal
from ..receipts import matches
from .local_visibility import HALO_SHA256, aperture, camera_records, compensated_input
from .phase_domain import APERTURE_SHA256, HERE, require
from .released_phase import Limb, density_on, opposite_x


SHOTS = 24
SEED = 42024


def nearby_face(chart, source):
    """Choose one face in the same component, nearest in enrolled contacts."""
    distance = dict.fromkeys(source, 0)
    queue = deque(source)
    while queue:
        p = queue.popleft()
        for q in chart.neighbors[p] - distance.keys():
            distance[q] = distance[p] + 1
            queue.append(q)
    choices = [(min(distance[p] for p in face), face) for face in chart.faces if face[0] in distance]
    return min(choices) if choices else (None, None)


def prepare(chart, source, pulse):
    a, b = source
    _, first, second, outward = chart.gateways[source]
    inputs = (SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3])
    require(sorted(inputs) == [0, 6], "Missing strict input")
    stocks, flux, _ = compensated_input(chart, source[inputs.index(6)], source)
    if pulse:
        for p, q in zip(pulse, pulse[1:] + pulse[:1], strict=True):
            flux[tuple(sorted((p, q)))] += 1 if p < q else -1
    terms = repair_terms(*inputs, flux[source])
    require(outward in {term.flux - term.prior_flux for term in terms}, "Unsigned archive source")
    fields = {}
    limbs = []
    for term in terms:
        if term.left not in fields:
            field = ElectricField(chart.edges, flux, faces=chart.faces)
            field.apply_term(a, b, term)
            material = dict(stocks)
            material[a], material[b] = term.left, term.right
            div = field.divergence()
            require(all(div.get(p, 0) == CHARGE_THIRDS[stock] for p, stock in material.items()),
                    "Birth violates Gauss law")
            fields[term.left] = field, material
        field, material = fields[term.left]
        require(material[b] == term.right and field.read(a, b) == term.flux, "Collar changes the field branch")
        limbs.append(Limb(material, field, Fraction(term.amplitude), term.collar, term.left))
    require(sum(s.amplitude**2 for s in limbs) == 1, "Missing birth outcome")
    return limbs


def field_branches(limbs):
    return {s.left_at_birth: s for s in limbs}


def localize(shot_records):
    """Return all addresses ever read at minus one unit. No stock or enrollment lookup."""
    return tuple(sorted({p for record in shot_records for p, q in record.items() if q == -3}))


def observer_ports(chart, records):
    indices = {p: i for i, p in enumerate(chart.sites)}
    ports = [[] for _ in chart.sites]
    for (a, b), (sa, sb) in zip(sorted(chart.edges), records["enrolled_slots"], strict=True):
        i, j = indices[a], indices[b]
        ports[i].append((sa, j))
        ports[j].append((sb, i))
    return ports, indices[records["center"]]


def received_charge(chart, receiver, field):
    """Forward a fresh classical bit for each local sum of oriented gateway readings."""
    ports, owner = receiver
    flags = [int(sum(field.read(p, q) for q in chart.neighbors[p]) == -3) for p in chart.sites]
    journal = observer_journal(ports, flags, owner)
    home = chart.sites[owner]
    negative = {home: 0} if journal["initial_load"] else {}
    seen = {home}
    for version in journal["versions"]:
        for batch in version["deliveries"]:
            for idx, flag in batch["readings"]:
                p = chart.sites[idx]
                require(p not in seen, "Duplicate charge pointer")
                seen.add(p)
                if flag:
                    negative[p] = version["version"]
    return negative, len(seen), journal["seal_version"]


def charge_bank(chart, receiver, limbs, rng):
    laws = Counter()
    for limb in limbs:
        laws[limb.left_at_birth] += limb.amplitude**2
    require(set(laws.values()) == {Fraction(1, 2)} and len(laws) == 2, "Unbalanced field bank")
    arrivals = [received_charge(chart, receiver, limb.field) for _, limb in sorted(field_branches(limbs).items())]
    panels = [dict.fromkeys(negative, -3) for negative, _, _ in arrivals]
    records = [panels[rng.randrange(2)] for _ in range(SHOTS)]
    discovered = localize(records)
    routes = {p: version for negative, _, _ in arrivals for p, version in negative.items()}
    require(len({(n, seal) for _, n, seal in arrivals}) == 1, "The field changed the journal routing")
    _, reached, seal = arrivals[0]
    return discovered, [sum(r.get(p) == -3 for r in records) for p in discovered], {
        "origins": reached, "seal_version": seal, "negative_versions": [routes[p] for p in discovered]}


def read_pointers(chart, endpoints, limbs):
    """Keep either the enclosed total or the two resolved values in orthogonal meter words."""
    a, b = endpoints
    seam = chart.edges.index(endpoints)
    translation = (tuple(3 if i == seam else 0 for i in range(len(chart.edges))),
                   (0,) * len(chart.faces))
    outcome_laws = {}
    for meter in ("union", "resolved"):
        measured = []
        charges = Counter()
        for limb in limbs:
            total = limb.field.enclosed(endpoints)
            word = (total,) if meter == "union" else (limb.field.enclosed([a]), limb.field.enclosed([b]))
            require(sum(word) == total, "Inconsistent overlapping boundary meter")
            charges[total] += limb.amplitude**2
            measured.append(replace(limb, collar=(limb.collar, word)))
        rho = density_on(chart, measured, endpoints, {seam}, set(), translation=translation)
        outcome_laws[meter] = (charges, Fraction(opposite_x(rho)), Fraction(2 * abs(rho[0, 1])))
    return outcome_laws


def pulse_reading(chart, source, face, pulsed):
    """Compare the driven face with the ordinary launch on matched replicas of each sign."""
    passive = field_branches(prepare(chart, source, None))
    for limb in passive.values():
        limb.field.step()
    result = []
    for sign, limb in sorted(field_branches(pulsed).items()):
        off = passive[sign].field._magnetic[face]
        on = limb.field._magnetic[face]
        result.append([sign, str(off), str(on)])
        require(on - off == -2, "Pulse failed to excite the free field")
    return result


def later_exchange(chart, source, receiver, limbs):
    """Exchange material and flux at the first subsequent rank touching the candidate."""
    rank = chart.gateways[source][0]
    later = [(r, edge) for edge, (r, *_) in chart.gateways.items() if r > rank and set(edge) & set(source)]
    first = min((r for r, _ in later), default=None)
    edges = sorted(edge for r, edge in later if r == first)
    require(len({p for edge in edges for p in edge}) == 2 * len(edges), "Overlapping same-rank services")
    outcomes = []
    for limb in field_branches(limbs).values():
        for p, q in edges:
            s1, s2 = limb.stocks[p], limb.stocks[q]
            old = limb.field.read(p, q)
            quiet, = repair_terms(s1, s2, old)
            require((quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (s1, s2, old, 1),
                    "Changed contact would not be an ordinary quiet service")
            exchange = swap_term(s1, s2, old)
            limb.field.apply_term(p, q, exchange)
            limb.stocks[p], limb.stocks[q] = exchange.left, exchange.right
        negative, _, _ = received_charge(chart, receiver, limb.field)
        outcomes.append(dict.fromkeys(negative, -3))
    return {"rank": first, "contacts": [list(edge) for edge in edges], "negative_support": list(localize(outcomes))}


def experiment(chart, source, receiver, rng):
    distance, face = nearby_face(chart, source)
    limbs = prepare(chart, source, face)
    branches = list(field_branches(limbs).values())
    # All sites after release carry either a single or a vacancy; verify the
    # ordinary term on every occupied pair type before taking a free wait.
    for stocks in {tuple(limb.stocks[p] for p in edge) for limb in branches for edge in chart.edges}:
        term, = repair_terms(*stocks)
        require((term.left, term.right, term.flux, term.amplitude, term.collar) == (*stocks, 0, 1, None),
                "Active ordinary material comparison")
    before = [limb.field.divergence() for limb in branches]
    for limb in branches:
        limb.field.step()
    after = [limb.field.divergence() for limb in branches]
    require(before == after, "Free field lost singleton flux")
    found, counts, journal = charge_bank(chart, receiver, limbs, rng)
    # Score the blind output before the source is used for any phase comparison.
    # A resolved endpoint outcome prepares a sharp localized charged branch.
    # Both signs enter the control, each with the same union charge as the intact birth.
    conditional = [list(localize([record])) for record in after]
    result = {"source": list(source), "rank": chart.gateways[source][0], "detected": list(found), "journal": journal,
              "minus_unit_counts": counts, "pulse_face": list(face) if face else None,
              "distance_to_pulse": distance, "conditional_charge_supports": sorted(conditional),
              "magnetic_off_on_by_sign": pulse_reading(chart, source, face, limbs) if face else None}
    if len(found) == 2 and found in chart.gateways:
        pointers = read_pointers(chart, found, limbs)
        # Preserve the measured law even if a candidate encloses another charge.
        require(pointers["union"][0] == pointers["resolved"][0], "Different total on identical routing")
        result["enclosed_thirds_and_probabilities"] = [[str(q), str(probability)] for q, probability
                                                        in sorted(pointers["union"][0].items())]
        result["opposite_x"] = {meter: str(values[1]) for meter, values in pointers.items()}
        result["visibility"] = {meter: str(values[2]) for meter, values in pointers.items()}
    else:
        result["enclosed_thirds_and_probabilities"] = result["opposite_x"] = result["visibility"] = None
    result["quiet_exchange"] = later_exchange(chart, source, receiver, limbs)
    return result


def report():
    inner = aperture()
    chart = aperture(halo=True)
    full = camera_records(halo=True)
    rings = dict(full["sites"])
    receiver = observer_ports(chart, full)
    sources = sorted(source for source, (_, first, _, _) in inner.gateways.items() if first >> 4 == 1)
    rng = random.Random(SEED)
    panels = []
    for source in sources:
        # On a six-cycle containing the seam, every vertex is within two
        # links of one endpoint (the other route between them has five links).
        source_rings = [rings[p] for p in source]
        require(max(source_rings) + 2 <= full["radius"], "A source face could leave the camera")
        record = experiment(chart, source, receiver, rng)
        record["source_rings"] = source_rings
        for key, camera in (("core_incident_faces", inner), ("complete_incident_faces", chart)):
            record[key] = [list(f) for f in camera.faces if any(tuple(sorted((p, q))) == source
                           for p, q in zip(f, f[1:] + f[:1], strict=True))]
        panels.append(record)
    return {"aperture_sha256": APERTURE_SHA256, "halo_sha256": HALO_SHA256,
            "owners": len(chart.sites), "receiver": full["center"], "enrolled": len(chart.edges),
            "hexagons": len(chart.faces), "free_field_updates": 1, "replicas_per_source": SHOTS,
            "seed": SEED, "any_source_missed_endpoint_probability_upper": str(Fraction(2 * len(panels), 2**SHOTS)),
            "both_found": sum(p["source"] == p["detected"] for p in panels),
            "phase_survives_union": sum(p["visibility"] is not None and p["visibility"]["union"] == "1"
                                        for p in panels),
            "phase_survives_resolved": sum(p["visibility"] is not None and p["visibility"]["resolved"] == "1"
                                           for p in panels),
            "moved_in_quiet_exchange": sum(p["quiet_exchange"]["negative_support"] != p["source"] for p in panels),
            "panels": panels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "persistence-source.json", result), "Different blind charge and phase readings")
        print({k: v for k, v in result.items() if k != "panels"})
    else:
        print(json.dumps(result, indent=2))
