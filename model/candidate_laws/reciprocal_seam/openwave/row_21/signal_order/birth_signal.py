"""Sharp material and electric influences at the disputed Level 202 contact."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from sympy import Matrix
from tools.strict_json import load

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ... import receipts
from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ....electric_archive import decode
from ...row_29.finite_pulse import charge_reference
from . import chart


OUT = Path(__file__).with_name("birth-signal.json")
DONOR, RECEIVER = 1597151117, 1597151114
ARMS = {"double": DOUBLE, "same_charge_single": WEAK_DOWN, "withheld_vacancy": VACANT}
STEP = Fraction(1, 3)


def incident_schedule(rows):
    """Read both ends of every service incident on the two named observers."""
    services = {}
    local = {o: bytes.fromhex(rows[o]["native_hex"])[0] for o in (DONOR, RECEIVER)}
    for owner in local:
        info = rows[owner]
        raw = bytes.fromhex(info["native_hex"])
        for slot, peer in enumerate(info["neighbors"]):
            back = info["reverse"][slot]
            other = bytes.fromhex(rows[peer]["native_hex"])
            word = raw[4+slot]
            own, remote, guard = word & 3, (word >> 2) & 3, word >> 4
            if other[4+back] != 16*guard+4*own+remote:
                raise ValueError("Material or electric contact fails the reciprocal read")
            rank = info["ranks"][slot]
            if rank is None:
                if guard != 3 or (info["electric"][slot], rows[peer]["electric"][back]) != (-128, -128):
                    raise ValueError("Refusal has an outgoing service record")
                continue
            if info["electric"][slot] != -rows[peer]["electric"][back]:
                raise ValueError("Electric primary changes disagree across the seam")
            if guard != int(abs(own-remote) == 2):
                raise ValueError("The archived guard differs from the native load rule")
            if owner == RECEIVER and peer == DONOR:
                continue
            services[rank, owner, peer] = [rank, owner, peer, own, remote, guard, info["electric"][slot]]

    ordered = [services[key] for key in sorted(services)]
    for rank, owner, peer, own, remote, strict, flux in ordered:
        if local[owner] != own or (peer in local and local[peer] != remote):
            raise ValueError("Opening or intermediate load differs from its service record")
        if strict:
            local[owner] = 1
            if peer in local:
                local[peer] = 1
    if local != {o: bytes.fromhex(rows[o]["native_hex"])[1] for o in local}:
        raise ValueError("Settled receiving records disagree with the scheduled repairs")
    return ordered


def contact(rows, schedule):
    # Before the candidate contact every named appointment is quiet. Vary only the
    # donor's opening stock. Allow every charge class consistent with its peer's load.
    prefix = schedule[:-1]
    rank, left, right, source, target, strict, flux = schedule[-1]
    if (rank, left, right, source, target, strict) != (43, DONOR, RECEIVER, 2, 0, 1):
        raise ValueError("The last incident appointment is not the selected strict birth")
    archived = [decode(bytes(v % 256 for v in rows[o]["electric"])) for o in (DONOR, RECEIVER)]
    arms = {}
    for name, donor in ARMS.items():
        local = {DONOR: donor, RECEIVER: VACANT}
        for _, owner, peer, _, other_load, guard, previous_flux in prefix:
            if guard or previous_flux or peer in local:
                raise ValueError("An earlier incident contact can change the physical intervention")
            for other, load in enumerate(LOADS):
                if load == other_load:
                    term, = repair_terms(local[owner], other, 0)
                    if (term.left, term.right, term.collar, term.flux, term.amplitude) != (local[owner], other, None, 0, 1):
                        raise ValueError("A prior repair changes a stock, collar or flux")
        outcomes = []
        for term in repair_terms(donor, VACANT, 0):
            if (term.flux, -term.flux) != (CHARGE_THIRDS[term.left]-CHARGE_THIRDS[donor],
                                           CHARGE_THIRDS[term.right]-CHARGE_THIRDS[VACANT]):
                raise ValueError("Source and receiver changes fail local charge conservation")
            outcomes.append({"stocks": [term.left, term.right], "loads": [LOADS[term.left], LOADS[term.right]],
                             "outward_flux_thirds": [term.flux, -term.flux],
                             "collar": list(term.collar) if term.collar is not None else None,
                             "amplitude": str(term.amplitude), "probability": str(abs(term.amplitude)**2)})
        arms[name] = outcomes
    deposited = [r["settled_charge"] for r in archived]
    if [r["initial_charge"] for r in archived] != [CHARGE_THIRDS[DOUBLE], 0]:
        raise ValueError("The initial electric charges do not identify the strict preparation")
    hits = [t for t in arms["double"] if t["outward_flux_thirds"][0] == flux and
            [CHARGE_THIRDS[x] for x in t["stocks"]] == deposited]
    weight = sum(Fraction(t["probability"]) for t in hits)
    if not hits or not all(r["booked_idle_comparison"] is None for r in archived):
        raise ValueError("The sharp electric cut is incompatible with the birth at rest")
    # Equal-prior source labels, decoded from a single receiving record.
    # The receiver has either a load reader or just its electric seam reader.
    discrimination = {}
    for readout in ("loads", "outward_flux_thirds"):
        laws = []
        for arm in ("double", "same_charge_single"):
            distribution = Counter()
            for term in arms[arm]:
                distribution[term[readout][1]] += Fraction(term["probability"])
            laws.append(distribution)
        p, q = laws
        success = sum(max(p[value], q[value]) for value in p.keys() | q.keys())/2
        discrimination[readout] = str(success)
    return {"preparations": arms, "archived_charge_thirds_after": deposited,
            "archived_donor_outward_flux_thirds": flux, "compatible_collar_outcomes": [t["collar"] for t in hits],
            "compatible_probability": str(weight), "equal_prior_success_at_receiver": discrimination}


def cycle_edges(face):
    return tuple(zip(face, face[1:]+face[:1], strict=True))


def enrolled_faces(rows):
    """Trace every closed physical face before applying the bilateral-service filter."""
    faces = set()
    for owner, row in rows.items():
        for initial in range(len(row["neighbors"])):
            face = []
            node, slot = owner, initial
            while node in rows and node not in face:
                face.append(node)
                record = rows[node]
                node, slot = record["neighbors"][slot], (record["reverse"][slot]+1) % 3
            if (node, slot) == (owner, initial):
                first = face.index(min(face))
                faces.add(tuple(face[first:]+face[:first]))
    active = [f for f in sorted(faces)
              if all(rows[a]["ranks"][rows[a]["neighbors"].index(b)] is not None for a, b in cycle_edges(f))]
    return len(faces), active


def booked_circuit(rows, faces, stations, expected_curl, expected_reads):
    """Return one charged stock on enrolled gateways, then open the four measured faces."""
    route = (1597150788, 1597150832, 1597150808, 1597151140, 1597151160,
             1597151163, 1597151161, 1597151114, 1597151115, 1597151112)
    home = route[0]
    ports = {a: [(s, b) for s, b in enumerate(row["neighbors"])
                 if b in rows and row["ranks"][s] is not None] for a, row in rows.items()}
    edges = sorted({tuple(sorted((a, b))) for a, links in ports.items() for _, b in links})
    references, initial = charge_reference(ports, home, (*route, DONOR))
    stocks = dict.fromkeys(rows, VACANT)
    stocks[home] = WEAK_DOWN
    stocks.update(dict.fromkeys(references, 1))  # three colour references of one third each
    parked = stocks.copy()
    launched = ElectricField(edges, initial, faces=faces)
    blank = ElectricField(edges, initial, faces=faces)

    def check_gauss(field, labels):
        charges = {owner: CHARGE_THIRDS[s] for owner, s in labels.items() if CHARGE_THIRDS[s]}
        if {owner: q for owner, q in field.divergence().items() if q} != charges:
            raise ValueError("Booked circuit flux disagrees with its occupied ports")

    check_gauss(blank, parked)
    ranks = []
    for a, b in cycle_edges(route):
        slot = rows[a]["neighbors"].index(b)
        back = rows[a]["reverse"][slot]
        rank = rows[a]["ranks"][slot]
        if (rank is None or rows[b]["neighbors"][back] != a or rows[b]["ranks"][back] != rank
                or (stocks[a], stocks[b]) != (WEAK_DOWN, VACANT)):
            raise ValueError("The charged circuit requires a bilateral booking into a vacancy")
        term = swap_term(stocks[a], stocks[b], launched.read(a,b))
        launched.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        ranks.append(rank)
        check_gauss(launched, stocks)
    if stocks != parked or stocks[RECEIVER] != VACANT:
        raise ValueError("The circuit failed to return the carrier or to empty the source receiver")

    changes = {edge: launched.read(*edge)-blank.read(*edge) for edge in edges}
    curl = [sum(launched.read(a,b)-blank.read(a,b) for a,b in cycle_edges(f)) for f in faces]
    if curl != expected_curl or changes[tuple(sorted((DONOR, RECEIVER)))] != 0:
        raise ValueError("The parked circuit failed to match the four archived curls independently of rank 43")
    readings = []
    for _ in expected_reads:
        before = [launched.read(*s)-blank.read(*s) for s in stations]
        for field in (launched, blank):
            field.step(STEP)
            check_gauss(field, parked)
        readings.append([str((launched.read(*s)-blank.read(*s)-old)/STEP)
                         for s, old in zip(stations, before, strict=True)])
    if readings != expected_reads:
        raise ValueError("A receiving seam distinguishes the circuit from the archived field source")
    return {"preparation_seams": len(edges), "charge_circuit_owners": list(route),
            "bilateral_service_ranks_in_booked_order": ranks, "parked_reference_owners": references,
            "source_receiver_load_after_return": LOADS[stocks[RECEIVER]],
            "changed_seams_after_return": sum(value != 0 for value in changes.values()),
            "rank_43_flux_change_after_return": int(changes[tuple(sorted((DONOR, RECEIVER)))]),
            "face_curl_thirds_after_return": list(map(int, curl)), "magnetic_readings_after_updates": readings}


def differential_field(rows, measured_flux):
    # All three arms are differences at a common exposure. Background absolute
    # electric fields can be added by linearity; the sharp archive measured changes.
    total, faces = enrolled_faces(rows)
    edges = sorted({tuple(sorted(e)) for f in faces for e in cycle_edges(f)})
    boundary = Matrix([[sum(int((a,b) == e)-int((b,a) == e) for a,b in cycle_edges(f))
                        for f in faces] for e in edges])
    # Read the complete archived primary change on every active face side,
    # independent of the branch calculation at the disputed source.
    primary = []
    strict = []
    for a, b in edges:
        slot = rows[a]["neighbors"].index(b)
        back = rows[a]["reverse"][slot]
        change = rows[a]["electric"][slot]
        if change != -rows[b]["electric"][back]:
            raise ValueError("An active face has inconsistent electric readbacks")
        primary.append(change)
        if bytes.fromhex(rows[a]["native_hex"])[4+slot] >> 4 == 1:
            strict.append([a, b, rows[a]["ranks"][slot]])
    impulse = Matrix(primary)
    coeff = (boundary.T * boundary).inv() * boundary.T * impulse
    transverse = boundary * coeff
    owners = sorted({owner for edge in edges for owner in edge})
    divergence = Matrix([[int(owner == a)-int(owner == b) for a, b in edges] for owner in owners])
    cycle_dimension = len(edges) - divergence.rank()
    if not (divergence * boundary).is_zero_matrix or boundary.rank() != cycle_dimension:
        raise ValueError("The enrolled faces do not span every divergence-free field on the aperture")
    # These are supplied initial data. Integer charge kicks and h=1/3 curl steps
    # from blank links only generate fractions whose denominators are powers of three.
    counter = Counter(tuple(sorted(e)) for f in faces for e in cycle_edges(f))
    stations = [min(e for e in cycle_edges(f) if counter[tuple(sorted(e))] == 1) for f in faces]
    signal = ElectricField(edges, faces=faces)
    # The archived change corresponds to either of two orthogonal collar records.
    birth = next(t for t in repair_terms(DOUBLE, VACANT) if t.flux == measured_flux)
    signal.apply_term(DONOR, RECEIVER, birth)
    if [signal.read(*e) for e in edges] != primary:
        raise ValueError("The single birth fails to reproduce the complete active-face primary record")
    pulse = ElectricField(edges, dict(zip(edges, map(Fraction, transverse), strict=True)), faces=faces)
    witness = stations[0]
    required_flux = pulse.read(*witness)
    if required_flux.denominator % 2:
        raise ValueError("The first receiving seam no longer witnesses an even flux denominator")
    control_preparation = {
        "cycle_dimension": cycle_dimension, "independent_face_boundaries": len(faces),
        "receiving_seam": list(witness), "required_outward_flux_thirds": str(required_flux),
    }
    quiet = ElectricField(edges, faces=faces)
    expected_charge = {DONOR: measured_flux, RECEIVER: -measured_flux}
    reads = []
    for tick in range(1, 7):
        outputs = []
        for field in (signal, pulse, quiet):
            initial = [field.read(*e) for e in stations]
            field.step(STEP)
            outputs.append([(field.read(*e)-value)/STEP for e, value in zip(stations, initial, strict=True)])
        if outputs[0] != outputs[1] or any(outputs[2]):
            raise ValueError("The field-only control lost the held magnetic response")
        for field, charge in ((signal, expected_charge), (pulse, {}), (quiet, {})):
            if {k:v for k,v in field.divergence().items() if v} != charge:
                raise ValueError("The curl measurement changed the enclosed source")
        reads.append(list(map(str, outputs[0])))
    return {"complete_physical_faces": total, "enrolled_faces": [list(f) for f in faces],
            "strict_services_on_active_faces": strict, "archived_face_curl_thirds": list(map(int, boundary.T*impulse)),
            "seam_count": len(edges), "receiving_oriented_seams": [list(e) for e in stations],
            "booked_circuit_control": booked_circuit(rows, faces, stations, list(boundary.T*impulse), reads),
            "rational_initial_field_control": control_preparation,
            "vacant_circulation_preparation": list(map(str, coeff)), "field_step": str(STEP),
            "magnetic_readings_after_updates": reads,
            "first_nonzero_field_update": [next((n for n, val in enumerate(col, 1) if Fraction(val)), None)
                                           for col in zip(*reads, strict=True)]}


def result():
    source = load(chart.OUT)
    rows = chart.load_chart(source)
    schedule = incident_schedule(rows)
    birth = contact(rows, schedule)
    return {"manifest_sha256": source["manifest_sha256"],
            "service_columns": ["rank", "owner", "peer", "owner_load", "peer_load", "strict", "outward_flux_thirds"],
            "incident_services": schedule, "birth": birth,
            "field": differential_field(rows, birth["archived_donor_outward_flux_thirds"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    observed = result()
    if args.verify:
        if not receipts.matches(OUT, observed):
            raise SystemExit("Different rank-43 material or field signal")
        print("Verified the strict material contact, matched charge control and held electric field readings.")
    else:
        print(json.dumps(observed, indent=2))
