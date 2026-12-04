"""Replay a phase-sensitive receiver on the six independently catalogued weak-Z preparations."""

import argparse
from collections import deque
from dataclasses import replace
from fractions import Fraction
import json

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from . import catalogue_phase
from .phase_domain import HERE, require
from .recovery_aperture import RegisterChart
from .released_phase import Limb, density_on, field_word, opposite_x


def balanced_field(circuit, stocks, endpoints):
    """Prepare a sharp Gauss reference on the component carrying the three named instruments."""
    root = endpoints[0]
    parent = {root: None}
    frontier = deque([root])
    while frontier:
        p = frontier.popleft()
        for q in sorted(circuit.neighbors[p] - parent.keys()):
            parent[q] = p
            frontier.append(q)
    require(set(endpoints) <= parent.keys(), "Disconnected receiver")
    residual = sum(CHARGE_THIRDS[v] for v in stocks.values())
    require(residual <= 0, "The preparation requires positive compensators")
    eligible = [p for p in parent if p not in endpoints]
    refs = eligible[:-residual]
    require(len(refs) == -residual, "Insufficient calibrated colour references")
    for p in refs:
        stocks[p] = 1
    charge = {p: CHARGE_THIRDS[stocks[p]] for p in parent}
    flux = {}
    for p in reversed(parent):
        q = parent[p]
        if q is not None:
            flux[p, q] = charge[p]
            charge[q] += charge[p]
    require(charge[root] == 0, "Unbalanced electric reference")
    return flux


def booked_limbs(case, native, circuit):
    a, b, r = native["source_partner_receiver"]
    stocks = dict.fromkeys(circuit.sites, VACANT)
    for p, terminal in zip((a, b), case["terminals"][:2], strict=True):
        stocks[p] = SHARP_STOCKS[terminal["material"][0]]
    require({stocks[a], stocks[b]} == {VACANT, DOUBLE}, "Different source loads")
    stocks[r] = min(native["compatible_spectator_labels"])
    flux = balanced_field(circuit, stocks, (a, b, r))
    blank = ElectricField(circuit.edges, flux, faces=circuit.faces)
    limbs = []
    for term in repair_terms(stocks[a], stocks[b], blank.read(a, b)):
        live = stocks.copy()
        field = ElectricField(circuit.edges, flux, faces=circuit.faces)
        field.apply_term(a, b, term)
        live[a], live[b] = term.left, term.right
        booking = swap_term(live[a], live[r], field.read(a, r))
        field.apply_term(a, r, booking)
        live[a], live[r] = booking.left, booking.right
        div = field.divergence()
        require(all(div.get(p, 0) == CHARGE_THIRDS[v] for p, v in live.items())
                and DOUBLE not in live.values(), "Invalid undriven preparation")
        limbs.append(Limb(live, field, Fraction(term.amplitude), term.collar, term.left))
    return limbs


def phase_controls(limbs):
    flipped = [replace(s, amplitude=-s.amplitude) if s.left_at_birth == WEAK_UP else s for s in limbs]
    copied = [replace(s, collar=(*s.collar, s.left_at_birth)) for s in limbs]
    return limbs, flipped, copied


def read_at(circuit, limbs, path, links, faces, calibration, tick):
    # Calibrate the translation from the signed launch path and clock, before the pointer read.
    shift = field_word(circuit, calibration)
    opened_links = {i for i, edge in enumerate(circuit.edges) if edge in links}
    opened_faces = set(faces)

    def pointer(preparation, electric, magnetic):
        rho = density_on(circuit, preparation, (path[0], path[-1]), electric, magnetic, translation=shift)
        return opposite_x(rho)

    # Omit a register whose first distinguishing word occurs at this very tick.
    missing_links = [i for i in opened_links if links[circuit.edges[i]] == tick]
    missing_faces = [i for i in opened_faces if faces[i] == tick]
    require(missing_links or missing_faces, "No first-difference witness")
    if missing_faces:
        register = min(missing_faces)
        omitted = list(circuit.faces[register])
        retained_links, retained_faces = opened_links, opened_faces - {register}
    else:
        register = min(missing_links)
        omitted = list(circuit.edges[register])
        retained_links, retained_faces = opened_links - {register}, opened_faces
    controls = phase_controls(limbs)
    readings = [pointer(arm, opened_links, opened_faces) for arm in controls]
    blocked = [pointer(arm, retained_links, retained_faces) for arm in controls]
    require(readings == [1, 0, Fraction(1, 2)], "Failed phase/control contrast")
    require(blocked == [Fraction(1, 2)] * 3, "The omitted register retained phase contrast")
    return {"tick": tick, "omitted_register": omitted,
            "opposite_X_intact_flipped_copied_omitted": list(map(str, [*readings, blocked[0]])),
            "opposite_X_omitted_intact_flipped_copied": list(map(str, blocked))}


def masked_return(circuit, limbs, path, faces, tick):
    """Commission inverse updates on selected faces and return the booked stock to its donor."""
    receiver, donor, held = path
    active_faces = tuple(circuit.faces[i] for i in sorted(faces))
    reunited = []
    for limb in limbs:
        field = limb.field
        inverse = ElectricField(circuit.edges, {edge: field.read(*edge) for edge in circuit.edges},
                                faces=active_faces)
        for face in active_faces:
            inverse._magnetic[face] = field._magnetic[face]
        for _ in range(tick):
            inverse.step(inverse=True)
        # Rejoin the unaddressed magnetic registers before taking the partial trace.
        returned = ElectricField(circuit.edges, {edge: inverse.read(*edge) for edge in circuit.edges},
                                 faces=circuit.faces)
        returned._magnetic.update(field._magnetic)
        returned._magnetic.update(inverse._magnetic)
        term = swap_term(limb.stocks[receiver], limb.stocks[donor], returned.read(receiver, donor))
        returned.apply_term(receiver, donor, term)
        stocks = limb.stocks.copy()
        stocks[receiver], stocks[donor] = term.left, term.right
        reunited.append(replace(limb, field=returned, stocks=stocks))
    source = tuple(sorted((donor, held)))
    seam = circuit.edges.index(source)
    launch = ElectricField(circuit.edges, {(donor, held): 3}, faces=circuit.faces)
    rho = density_on(circuit, reunited, (donor, held), {seam}, set(), translation=field_word(circuit, launch))
    return opposite_x(rho)


def report():
    # The catalogue reader authenticates both terminal replicas and camera records at each site.
    native_cases = catalogue_phase.result()["cases"]
    cases = json.loads(catalogue_phase.INPUTS.read_bytes())
    result = []
    for case, native in zip(cases, native_cases, strict=True):
        a, b, receiver = native["source_partner_receiver"]
        path = (receiver, a, b)
        circuit = RegisterChart(case)
        links, faces = circuit.first_difference(path)
        tick = max([*links.values(), *faces.values()])
        launch = dict.fromkeys(zip(path, path[1:]), 3)
        calibration = ElectricField(circuit.edges, launch, faces=circuit.faces)
        limbs = booked_limbs(case, native, circuit)
        for _ in range(tick):
            calibration.step()
            for limb in limbs:
                limb.field.step()
        readout = read_at(circuit, limbs, path, links, faces, calibration, tick)
        returns = [masked_return(circuit, arm, path, faces, tick) for arm in phase_controls(limbs)]
        require(returns == [1, 0, Fraction(1, 2)], "The selected return lost the prepared phase contrast")
        result.append({"run": case["run"], "tag": case["tag"], "path": list(path),
                       **readout, "return_faces": len(faces), "opposite_X_after_return": str(returns[0]),
                       "opposite_X_after_phase_reversed_return": str(returns[1]),
                       "opposite_X_after_unread_copy_return": str(returns[2])})
    return {"catalogue_inputs_sha256": catalogue_phase.INPUT_HASH, "replays": result}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "recovery-meter.json", result), "Different delayed phase records")
        print("Verified direct and returned phase controls on all six matched catalogue deliveries.")
    else:
        print(json.dumps(result, indent=2))
