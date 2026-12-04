"""Read a released pair's phase on its terminal stocks and the connecting electric path."""

import argparse
from collections import deque
from dataclasses import dataclass, replace
from fractions import Fraction
from hashlib import sha256
import json
from math import exp, isqrt
import random

import sympy as sp

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from .phase_domain import APERTURE_SHA256, HERE, enrolled_hexagons, require
from .released_phase import Limb, density_on, field_word, opposite_x


WAITS = (0, 1, 3, 7)
SHOTS = 8192
SEED = 41047
EPSILON = Fraction(1, 40)
SOURCE = (1557806313, 1557806318)
RECEIVER = 1557806315
CONTROL = (1557806150, 1557806151)
HALO_SHA256 = "ce0d31c8f67577f74d7dadfe7180983676201466ad2c3433eeae716010045f31"


@dataclass(frozen=True)
class Aperture:
    sites: tuple
    edges: tuple
    faces: tuple
    neighbors: dict
    gateways: dict


def camera_records(*, halo=False):
    raw = (HERE / "phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different electric camera")
    camera = json.loads(raw)
    if halo:
        outer = (HERE / "persistence-halo.json").read_bytes()
        require(sha256(outer).hexdigest() == HALO_SHA256, "Different outer camera")
        extra = json.loads(outer)
        require(extra["inner_sha256"] == APERTURE_SHA256 and
                all(camera[k] == extra[k] for k in ("run", "center", "manifest_sha256")),
                "Camera and outer readings belong to different runs")
        camera["radius"] = extra["radius"]
        camera["enrolled_slots"] = extra["enrolled_slots"]
        for key in ("sites", "gateways"):
            camera[key] = sorted(camera[key] + extra[key])
    return camera


def aperture(*, halo=False):
    camera = camera_records(halo=halo)
    sites = tuple(sorted(p for p, _ in camera["sites"]))
    neighbors = {p: set() for p in sites}
    gateways = {(a, b): (rank, first, second, outward)
                for a, b, rank, first, second, outward in camera["gateways"] if rank is not None}
    for a, b in gateways:
        neighbors[a].add(b)
        neighbors[b].add(a)
    return Aperture(sites, tuple(gateways), tuple(enrolled_hexagons(neighbors)), neighbors, gateways)


def compensated_input(chart, double, path):
    """Prepare a double and three fixed unit charges with connecting flux lines."""
    stocks = dict.fromkeys(chart.sites, 0)
    stocks[double] = 6
    flux = dict.fromkeys(chart.edges, 0)
    parent = {double: None}
    queue = deque([double])
    refs = []
    while queue and len(refs) < 3:
        p = queue.popleft()
        if p not in path:
            stocks[p] = 1
            refs.append(p)
            x = p
            while parent[x] is not None:
                y = parent[x]
                flux[tuple(sorted((x, y)))] += 1 if x < y else -1
                x = y
        for q in sorted(chart.neighbors[p] - parent.keys()):
            parent[q] = p
            queue.append(q)
    require(len(refs) == 3, "Missing charge references")
    return stocks, flux, refs


def prepare(chart, source, receiver):
    a, b = source
    path = (receiver, a, b) if receiver else (a, b)
    birth = chart.gateways[source]
    require(birth[1:3] == (24, 18), "Different native vacancy-double contact")
    booking = None
    if receiver:
        booking = chart.gateways[tuple(sorted((a, receiver)))]
        require(a < receiver and booking[:3] == (25, 1, 4) and booking[0] > birth[0],
                "Different subsequent single-vacancy receiver contact")
    initial, flux, refs = compensated_input(chart, b, path)
    columns = repair_terms(0, 6, flux[source])
    require(any(t.flux - t.prior_flux == birth[3] for t in columns), "Unmatched archive outcome")
    limbs = []
    for term in columns:
        stocks = initial.copy()
        field = ElectricField(chart.edges, flux, faces=chart.faces)
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        if receiver:
            handoff = swap_term(stocks[a], stocks[receiver], field.read(a, receiver))
            field.apply_term(a, receiver, handoff)
            stocks[a], stocks[receiver] = handoff.left, handoff.right
        divergence = field.divergence()
        require(all(divergence.get(p, 0) == CHARGE_THIRDS[v] for p, v in stocks.items()), "Gauss mismatch")
        # All future ordinary material comparisons on this preparation are identities.
        for p, q in chart.edges:
            quiet, = repair_terms(stocks[p], stocks[q], field.read(p, q))
            require((quiet.left, quiet.right, quiet.flux, quiet.amplitude, quiet.collar) ==
                    (stocks[p], stocks[q], quiet.prior_flux, 1, None), "Unexpected matter response")
        limbs.append(Limb(stocks, field, term.amplitude, term.collar, term.left))
    require(sum(s.amplitude**2 for s in limbs) == 1, "Incomplete native birth columns")
    return path, refs, birth, booking, limbs


def difference(chart, limbs):
    upper = field_word(chart, next(s.field for s in limbs if s.left_at_birth == 4))
    lower = field_word(chart, next(s.field for s in limbs if s.left_at_birth == 5))
    return tuple(tuple(x-y for x, y in zip(a, b, strict=True)) for a, b in zip(upper, lower, strict=True))


def count_bank(density, rng):
    # A quarter-wave plate on one sign followed by the same joint opposite-sign meter
    # supplies the second quadrature. Each setting uses fresh independent copies.
    plate = sp.diag(1, sp.I)
    probabilities = [Fraction(sp.simplify(opposite_x(rho))) for rho in (density, plate * density * plate.H)]
    counts = []
    for ratio in probabilities:
        require(0 <= ratio <= 1, "Invalid pointer probability")
        counts.append(sum(rng.randrange(ratio.denominator) < ratio.numerator for _ in range(SHOTS)))
    quadratures = [2 * Fraction(k, SHOTS) - 1 for k in counts]
    # Distance of the simultaneous confidence rectangle to the origin and its far corner.
    low = sum(max(0, abs(x) - 2*EPSILON)**2 for x in quadratures)
    high = min(1, sum((abs(x) + 2*EPSILON)**2 for x in quadratures))
    def floor_milli(square):
        return isqrt(int(square * 10**6))
    lower, upper = floor_milli(low), floor_milli(high)
    upper += int(upper**2 < high * 10**6)
    require(lower <= upper, "The count interval excludes all qubit visibilities")
    return {"opposite_probabilities": list(map(str, probabilities)), "opposite_counts": counts,
            "visibility_interval_thousandths": [lower, upper]}


def panel(chart, source, receiver, rng):
    path, refs, birth, booking, limbs = prepare(chart, source, receiver)
    path_ids = {chart.edges.index(tuple(sorted((a, b)))) for a, b in zip(path, path[1:])}
    initial, initial_b = difference(chart, limbs)
    shift = dict.fromkeys(chart.edges, 0)
    for a, b in zip(path, path[1:]):
        shift[tuple(sorted((a, b)))] += 3 if a < b else -3
    require(initial == tuple(shift.values()) and not any(initial_b), "Different dressed local phase basis")
    curls = [sum(shift[tuple(sorted((a,b)))] * (1 if a < b else -1)
                 for a,b in zip(face, face[1:] + face[:1], strict=True)) for face in chart.faces]
    endpoints = path[0], path[-1]
    data = []
    phases = [sp.S.One] * len(limbs)
    for tick in range(max(WAITS) + 1):
        if tick in WAITS:
            de, db = difference(chart, limbs)
            if not any(curls):
                require(de == initial and not any(db), "Curl-free field difference propagated")
            # The fixed Gauss-preserving sign exchange translates by +3 along
            # the launch route, using the same calibration at every wait.
            rho = density_on(chart, limbs, endpoints, path_ids, set(), translation=(initial, initial_b))
            # The field gate attaches the same phase to each collar for a given sign.
            by_sign = {}
            for limb, phase in zip(limbs, phases, strict=True):
                require(by_sign.setdefault(limb.left_at_birth, phase) == phase, "Collar-dependent phase")
            gates = sp.diag(by_sign[4], by_sign[5])
            twisted = (gates * rho * gates.H).applyfunc(sp.simplify)
            # Independent check using the constant enclosed charge at the receiver.
            twist = sp.diag(1, ((3 + 4*sp.I)/5)**tick)
            require(twisted == (twist * rho * twist.H).applyfunc(sp.simplify), "Wrong accumulated field phase")
            copied = [replace(s, collar=(s.collar, s.left_at_birth)) for s in limbs]
            dephased = density_on(chart, copied, endpoints, path_ids, set(), translation=(initial, initial_b))
            require(dephased == sp.eye(2)/2 and list(dephased.diagonal()) == list(rho.diagonal()),
                    "Unobserved sign record changed sharp weights")
            data.append({"free_updates": tick, "different_remote_electric": sum(
                bool(v) for i, v in enumerate(de) if i not in path_ids), "different_magnetic": sum(map(bool, db)),
                "coherent": count_bank(rho, rng), "field_twist": count_bank(twisted, rng),
                "unread_copy": count_bank(dephased, rng)})
        if tick < max(WAITS):
            for i, limb in enumerate(limbs):
                charge = limb.field.enclosed([endpoints[0]])
                require(charge == CHARGE_THIRDS[limb.left_at_birth], "The field gate lost its charged endpoint")
                if charge < 0:
                    phases[i] *= (3 + 4*sp.I)/5
                limb.field.step()
    return {"birth": list(source), "rank": birth[0], "archived_outward": birth[3], "route": list(path),
            "receiver_contact": list(booking) if booking else None, "fixed_colour_references": refs,
            "birth_collar_left_and_amplitude": [[list(s.collar), s.left_at_birth, str(s.amplitude)] for s in limbs],
            "faces_with_initial_differential_curl": sum(map(bool, curls)), "readings": data}


def result():
    chart = aperture()
    rng = random.Random(SEED)
    panels = [panel(chart, source, receiver, rng) for source, receiver in
              ((SOURCE, None), (SOURCE, RECEIVER), (CONTROL, None))]
    proportions = len(panels)*len(WAITS)*3*2
    require(2 * proportions * exp(-2*SHOTS*float(EPSILON)**2) < .01, "Invalid joint tail budget")
    return {"aperture_sha256": APERTURE_SHA256, "owners": len(chart.sites), "enrolled": len(chart.edges),
            "enrolled_hexagons": len(chart.faces), "seed": SEED, "shots_per_setting": SHOTS,
            "simultaneous_proportions": proportions, "hoeffding_half_width": str(EPSILON),
            "paired_meter_settings": ["opposite_x", "opposite_x_after_quarter_plate"], "panels": panels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "local_visibility.json", data), "Different local detector records")
        print("Verified local phase quadratures, controls and 72 simulated count banks.")
    else:
        print(json.dumps(data, indent=2))
