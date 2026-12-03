"""Trace the records accessible to a weak-pair observer after free electric updates."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from ..row_30.collective_response import PROBE, geometry
from .free_meter import effects


HERE = Path(__file__).resolve().parent
WIRING = HERE.parent / "row_30/collective-wiring.json"
WIRING_SHA256 = "9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0"
WAITS = (0, 1, 2, 3, 4, 5, 6, 18)


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Chart:
    edges: tuple
    faces: tuple
    sites: tuple
    source: tuple
    receiver: int
    gradient: tuple
    initial: dict


def load_chart():
    raw = WIRING.read_bytes()
    require(sha256(raw).hexdigest() == WIRING_SHA256, "Different Level 202 wiring")
    wiring = json.loads(raw)
    edges, faces, sites, divergence, boundary = geometry(wiring)
    birth = wiring["source"]
    a, b = birth["a"], birth["b"]
    require(birth["rank"] == 49 and birth["strict"] and birth["outward"] == -3
            and [r & 3 for r in birth["receipts"]] == [0, 2], "Different birth preparation")
    handoff, = [e for e in wiring["edges"] if b in (e["a"], e["b"]) and e["rank"] == 50]
    r, = set((handoff["a"], handoff["b"])) - {b}
    require(r != a and not handoff["strict"] and [s & 3 for s in handoff["receipts"]] == [1, 1],
            "Different subsequent receiver")
    # Match the three colour references and curl-free field of the source experiment.
    initial = dict.fromkeys(sites, VACANT)
    initial[b] = DOUBLE
    for home in (PROBE[0], 1557806171, 1557806904):
        initial[home] = 1
    rho = sp.Matrix([CHARGE_THIRDS[initial[p]] for p in sites])
    d = divergence[:-1, :]
    gradient = d.T * (d * d.T).inv() * rho[:-1, :]
    require(divergence * gradient == rho and boundary.T * gradient == sp.zeros(len(faces), 1)
            and initial[r] == VACANT, "Unbalanced preparation or occupied receiver")
    return Chart(tuple(edges), tuple(map(tuple, faces)), tuple(sites), (a, b), r,
                 tuple(map(Fraction, gradient)), initial)


@dataclass
class Limb:
    stocks: dict
    field: ElectricField
    amplitude: Fraction
    collar: tuple
    left_at_birth: int


def prepare(chart, booked):
    a, b = chart.source
    birth_flux = chart.gradient[chart.edges.index((a, b))]
    limbs = []
    for term in repair_terms(VACANT, DOUBLE, birth_flux):
        field = ElectricField(chart.edges, dict(zip(chart.edges, chart.gradient, strict=True)), faces=chart.faces)
        field.apply_term(a, b, term)
        stocks = chart.initial.copy()
        stocks[a], stocks[b] = term.left, term.right
        if booked:
            receiver = chart.receiver
            swap = swap_term(stocks[b], stocks[receiver], field.read(b, receiver))
            field.apply_term(b, receiver, swap)
            stocks[b], stocks[receiver] = swap.left, swap.right
        require(field.divergence() == {p: CHARGE_THIRDS[s] for p, s in stocks.items()},
                "The release changed the calibrated Gauss sector")
        # Any ordinary enrolled material service on this prepared chart returns its input.
        for p, q in chart.edges:
            prior = field.read(p, q)
            quiet, = repair_terms(stocks[p], stocks[q], prior)
            require((quiet.left, quiet.right, quiet.flux, quiet.collar, quiet.amplitude)
                    == (stocks[p], stocks[q], prior, None, 1), "Active matter service during free wait")
        limbs.append(Limb(stocks, field, Fraction(term.amplitude), term.collar, term.left))
    require(sum(s.amplitude**2 for s in limbs) == 1, "Incomplete native birth")
    return limbs


def field_word(chart, field):
    return (tuple(field.read(*edge) for edge in chart.edges),
            tuple(field._magnetic[face] for face in chart.faces))


def density_on(chart, limbs, endpoints, electric_indices, magnetic_indices, *, translation=None):
    """Reduce to the two dressed endpoint words, tracing the collar and unread field.

    With a supplied translation, the sign exchange takes a lower word to an
    upper word by adding that shift on the retained field. Distinct residual
    field words then give separate columns even on a fully open aperture.
    """
    groups = {}
    visible = {}
    for limb in limbs:
        electric, magnetic = field_word(chart, limb.field)
        spins = tuple(limb.stocks[p] for p in endpoints)
        require(set(spins) == {WEAK_UP, WEAK_DOWN}, "Release lacks two distinct weak signs")
        index = int(spins[0] == WEAK_DOWN)
        word = (spins, tuple(electric[i] for i in sorted(electric_indices)),
                tuple(magnetic[i] for i in sorted(magnetic_indices)))
        require(visible.setdefault(index, word) == word, "Collar changes the retained basis")
        environment = (limb.collar, tuple(limb.stocks[p] for p in chart.sites if p not in endpoints),
                       tuple(x for i, x in enumerate(electric) if i not in electric_indices),
                       tuple(x for i, x in enumerate(magnetic) if i not in magnetic_indices))
        if translation is not None:
            de, db = translation
            # Compare both branches in the lower sign's coordinates.
            environment += (tuple(electric[i] - (1 - index) * de[i] for i in sorted(electric_indices)),
                            tuple(magnetic[i] - (1 - index) * db[i] for i in sorted(magnetic_indices)))
        column = groups.setdefault(environment, sp.zeros(2, 1))
        column[index] += limb.amplitude
    density = sum((v * v.H for v in groups.values()), sp.zeros(2))
    require(density.trace() == 1, "Partial trace lost a birth outcome")
    return density


@cache
def opposite_x_effect():
    minus, _, plus = next(effects())
    meter = np.kron(plus, minus) + np.kron(minus, plus)
    size = len(CHARGE_THIRDS)
    words = [WEAK_UP * size + WEAK_DOWN, WEAK_DOWN * size + WEAK_UP]
    return sp.Matrix(meter[np.ix_(words, words)]).applyfunc(sp.Rational)


def opposite_x(density):
    return (opposite_x_effect() * density).trace()


def panel(chart, booked):
    limbs = prepare(chart, booked)
    a, b = chart.source
    endpoints = (a, chart.receiver if booked else b)
    representatives = {limb.left_at_birth: limb for limb in limbs}
    stations = {a, b, *endpoints}
    route = (a, b, chart.receiver) if booked else (a, b)
    # Upper minus lower carries +3 thirds along the oriented route. Program
    # the detector from this launch current and its clock, before reading any limb.
    launch = dict.fromkeys(zip(route, route[1:]), 3)
    calibration = ElectricField(chart.edges, launch, faces=chart.faces)
    birth_translation = field_word(chart, calibration)
    path = {chart.edges.index(tuple(sorted(edge))) for edge in launch}
    source_face, = [i for i, face in enumerate(chart.faces) if stations <= set(face)]
    require(source_face == 0, "The release path is outside the first face")
    all_seams, all_faces = set(range(len(chart.edges))), set(range(len(chart.faces)))
    apertures = {"endpoints": (set(), set()), "path": (path, set())}
    for width in range(1, len(chart.faces) + 1):
        faces = set(range(source_face, source_face + width))
        loops = [chart.faces[i] for i in faces]
        seams = {tuple(sorted((p, q))) for loop in loops for p, q in zip(loop, loop[1:] + loop[:1])}
        apertures[f"first_{width}_faces"] = ({i for i, edge in enumerate(chart.edges) if edge in seams}, faces)
    apertures["all_electric_only"] = (all_seams, set())
    apertures["all_magnetic_only"] = (set(), all_faces)
    history = []
    for n in range(max(WAITS) + 1):
        if n in WAITS:
            upper = field_word(chart, representatives[WEAK_UP].field)
            lower = field_word(chart, representatives[WEAK_DOWN].field)
            de, db = (tuple(x-y for x, y in zip(s, t, strict=True)) for s, t in zip(upper, lower, strict=True))
            translation = field_word(chart, calibration)
            require(translation == (de, db), "Programmed field translation misses the native birth branches")
            comparison = {name: str(opposite_x(density_on(chart, limbs, endpoints, *parts, translation=translation)))
                          for name, parts in apertures.items()}
            full = density_on(chart, limbs, endpoints, all_seams, all_faces, translation=translation)
            require(full == sp.Matrix([[1, -1], [-1, 1]]) / 2, "Wrong full-word phase under the phase-free lift")
            fixed = density_on(chart, limbs, endpoints, all_seams, all_faces, translation=birth_translation)
            history.append({"free_steps": n, "electric_upper_minus_lower": list(map(str, de)),
                            "magnetic_upper_minus_lower": list(map(str, db)),
                            "joint_opposite_x": comparison,
                            "fixed_birth_translation_full_aperture_opposite_x": str(opposite_x(fixed))})
        if n < max(WAITS):
            calibration.step()
            for limb in limbs:
                limb.field.step()
    return history


def result():
    chart = load_chart()
    born = prepare(chart, False)
    whole = density_on(chart, born, chart.source, set(range(len(chart.edges))), set(range(len(chart.faces))))
    phase = sp.diag(1, sp.I)
    flip = sp.diag(1, -1)
    controls = {"intact": whole, "quarter_turn": phase * whole * phase.H,
                "phase_reversed": flip * whole * flip.H, "dephased": sp.diag(*whole.diagonal())}
    return {
        "wiring_sha256": WIRING_SHA256, "source": list(chart.source), "receiver": chart.receiver,
        "archived_birth": {"rank": 49, "outward_thirds": -3}, "archived_receiver_contact": {
            "rank": 50, "sharp_loads": [1, 1]},
        "booked_receiver_prepared_load": chart.initial[chart.receiver],
        "field_unit": "e/3", "field_step": "1/3", "edges": chart.edges, "faces": chart.faces,
        "initial_gradient": list(map(str, chart.gradient)),
        "initial_colour_references": [p for p in chart.sites if chart.initial[p] == 1],
        "birth_terms": [{"collar": s.collar, "material": [s.stocks[p] for p in chart.source],
                         "amplitude": str(s.amplitude)} for s in born],
        "birth_opposite_x": {name: str(opposite_x(density)) for name, density in controls.items()},
        "birth_opposite_x_with_quarter_plate": {
            name: str(opposite_x(phase * density * phase.H)) for name, density in controls.items()},
        "forward_coherent_lift": "Unit-amplitude permutation of each exact electric and magnetic basis word",
        "joint_opposite_x_translation": "Upper minus lower on the retained field, propagated from the signed launch current for the specified wait",
        "parked": panel(chart, False), "booked": panel(chart, True),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "released-phase.json", data), "Different released pair comparison")
        print("Verified both releases, all native birth terms and every recorded field lag.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
