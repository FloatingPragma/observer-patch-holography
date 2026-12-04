"""Compare two native weak singles on enrolled vacancy routes with a matched reference clock."""

import argparse
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import exp
from pathlib import Path
import random

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from ..row_04.local_visibility import aperture, compensated_input
from ..row_04.phase_domain import APERTURE_SHA256, require
from ..row_04.released_phase import field_word


HERE = Path(__file__).resolve().parent
RING = (1557804353, 1557804866, 1557804867, 1557804864, 1557804352, 1557804355)
SPUR = 1557804878
SOURCES = ((1557804358, 1557804364), (1557804865, 1557804876))
STAGING = ((1557804364, RING[0]), (1557804865, RING[2]))
HERALDS = tuple(product((WEAK_UP, WEAK_DOWN), repeat=2))
SCHEDULES = {"stopped": 0, "interleaved": 1}
SHOTS = 8192
METER_SEED = 702202
HALF_WIDTH = Fraction(1, 40)


def route_words():
    a, hub, b, d, e, f = RING
    around = ((b, d), (d, e), (e, f), (a, hub), (hub, b), (f, a))
    return {
        "reference": ((a, hub), (hub, SPUR), (SPUR, hub), (hub, a), (b, hub), (hub, b)),
        "tree": ((a, hub), (hub, SPUR), (b, hub), (hub, a), (SPUR, hub), (hub, b)),
        "ring_cw": around,
        "ring_ccw": tuple((q, p) for p, q in reversed(around)),
    }


def _gauss(chart, stocks, field):
    divergence = field.divergence()
    require(all(divergence.get(p, 0) == CHARGE_THIRDS[stocks[p]] for p in chart.sites),
            "The complete charge and flux records disagree")


def _source_input(chart):
    protected = set(RING) | {SPUR} | set().union(*SOURCES)
    stocks = dict.fromkeys(chart.sites, VACANT)
    flux = dict.fromkeys(chart.edges, 0)
    references = []
    for edge in SOURCES:
        rank, first, second, _ = chart.gateways[edge]
        require(first >> 4 == second >> 4 == 1 and (first & 3, second & 3) == (0, 2),
                f"Expected a strict vacancy-double source at rank {rank}")
        double = edge[1]
        _, lines, refs = compensated_input(chart, double, protected)
        stocks[double] = DOUBLE
        for p in refs:
            stocks[p] = 1
        for seam, current in lines.items():
            flux[seam] += current
        protected.update(refs)
        references.extend(refs)
    return stocks, flux, references


def _columns(chart, flux):
    columns = []
    for edge, (donor, _) in zip(SOURCES, STAGING, strict=True):
        _, first, second, outward = chart.gateways[edge]
        terms = repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3], flux[edge])
        selected = [term for term in terms if (term.left, term.right)[edge.index(donor)] == WEAK_DOWN]
        require(len(terms) == 4 and len(selected) == 2 and
                all(term.flux - term.prior_flux == outward for term in selected),
                "The archive does not support the charged source outcome")
        columns.append(terms)
    return columns


def _transfer(chart, stocks, field, donor, receiver, *, blank=False):
    require(receiver in chart.neighbors[donor], "Command crosses an unenrolled seam")
    require(stocks[receiver] == VACANT and (blank or stocks[donor] in (WEAK_UP, WEAK_DOWN)),
            "A charged/neutral single must enter a vacant receiver")
    term = swap_term(stocks[donor], stocks[receiver], field.read(donor, receiver))
    field.apply_term(donor, receiver, term)
    stocks[donor], stocks[receiver] = term.left, term.right
    require(term.collar is None and abs(term.amplitude) == 1,
            "The booked exchange must be a unitary transfer without a collar")
    return term


def prepare(chart, herald=(WEAK_DOWN, WEAK_DOWN)):
    """Return all stocks and the field after the named source outcomes and two staging moves."""
    require(herald in HERALDS, "Expected one measured weak port per source")
    stocks, flux, _ = _source_input(chart)
    field = ElectricField(chart.edges, flux, faces=chart.faces)
    _gauss(chart, stocks, field)
    for edge, (donor, _), port, terms in zip(SOURCES, STAGING, herald, _columns(chart, flux), strict=True):
        candidates = [term for term in terms if (term.left, term.right)[edge.index(donor)] == port]
        require(len({(t.left, t.right, t.flux) for t in candidates}) == 1,
                "The same sharp herald has inequivalent material or electric outcomes")
        term = candidates[0]
        field.apply_term(*edge, term)
        stocks[edge[0]], stocks[edge[1]] = term.left, term.right
    for donor, receiver in STAGING:
        _transfer(chart, stocks, field, donor, receiver)
    _gauss(chart, stocks, field)
    # Ordinary comparisons on the staged domain have no further strict vacancy-double inputs.
    require(DOUBLE not in stocks.values(), "A residual double can write during free propagation")
    return stocks, field


@dataclass
class Arm:
    stocks: dict
    field: ElectricField
    destinations: tuple
    moving_origins: tuple
    currents: tuple
    amplitude: sp.Expr


def replay(chart, stocks, field, word, ticks, *, blank=False):
    """Run booked swaps with the native current and field clock on a fresh copy."""
    require(ticks in (0, 1), "Unsupported field clock")
    require(not blank or all(stock == VACANT for stock in stocks.values()),
            "The blank preparation contains a material stock")
    stocks = stocks.copy()
    field = deepcopy(field)
    origins = {RING[0]: 0, RING[2]: 1} if not blank else {}
    moving = []
    currents = []
    amplitude = sp.S.One
    for p, q in word:
        term = _transfer(chart, stocks, field, p, q, blank=blank)
        if not blank:
            require(p in origins and q not in origins, "A worldline collided or moved an untracked single")
            origins[q] = origins.pop(p)
            moving.append(origins[q])
        currents.append(term.flux - term.prior_flux)
        amplitude *= term.amplitude
        if ticks:
            field.step()  # The commissioned coherent lift of a free field step is unsigned.
    _gauss(chart, stocks, field)
    return Arm(stocks, field, tuple(sorted(origins, key=origins.get)), tuple(moving), tuple(currents), amplitude)


def _difference(chart, exchange, reference):
    return tuple(Fraction(x-y) for a, b in zip(field_word(chart, exchange), field_word(chart, reference), strict=True)
                 for x, y in zip(a, b, strict=True))


@dataclass(frozen=True)
class Case:
    name: str
    schedule: str
    displacement: tuple
    input_displacement: tuple
    sharp_overlap: int
    marked_overlap: int
    coherence: sp.Expr


def _measure(chart, stocks, field, schedule, *, blank=False):
    ticks = SCHEDULES[schedule]
    words = route_words()
    reference = replay(chart, stocks, field, words["reference"], ticks, blank=blank)
    require(blank or reference.destinations == (RING[0], RING[2]), "The reference exchanged the two cores")
    cases = []
    for name in ("tree", "ring_cw", "ring_ccw"):
        exchange = replay(chart, stocks, field, words[name], ticks, blank=blank)
        require(len(words[name]) == len(words["reference"]), "Different reference duration")
        require(blank or exchange.destinations == (RING[2], RING[0]), "The moving cores did not exchange")
        delta = _difference(chart, exchange.field, reference.field)
        overlap = int(exchange.stocks == reference.stocks and not any(delta))
        pulled = delta
        if ticks:
            # Both arms have the same linear field evolution. Undo it on their
            # difference. The inverse needs both electric and magnetic records.
            relative = ElectricField(chart.edges, dict(zip(chart.edges, delta[:len(chart.edges)], strict=True)),
                                     faces=chart.faces)
            relative._magnetic.update(zip(chart.faces, delta[len(chart.edges):], strict=True))
            for _ in words[name]:
                relative.step(inverse=True)
            electric, magnetic = field_word(chart, relative)
            pulled = electric + magnetic
        # A distinguishable origin marker is an extra orthogonal record.
        marked = overlap * int(reference.destinations == exchange.destinations)
        coherence = sp.expand(overlap * reference.amplitude.conjugate() * exchange.amplitude)
        cases.append(Case(name, schedule, delta, pulled, overlap, marked, coherence))
    return tuple(cases)


@cache
def native_cases():
    """Lower/lower herald: full field displacement in output and common input clock frames."""
    chart = aperture()
    stocks, field = prepare(chart)
    return tuple(case for schedule in SCHEDULES for case in _measure(chart, stocks, field, schedule))


def _vector_receipt(chart, vector):
    return {
        "changed_electric": sum(bool(x) for x in vector[:len(chart.edges)]),
        "changed_magnetic": sum(bool(x) for x in vector[len(chart.edges):]),
        "sha256_csv_rationals": sha256(",".join(map(str, vector)).encode("ascii")).hexdigest(),
    }


def path_meter(banks, weights, blank):
    """Simulated fresh copies on a balanced path controller with a phase-free field lift."""
    rng = random.Random(METER_SEED)
    rows = []

    def observe(ports, case, control, coherence):
        # A balanced X or Y analyzer reads the real or imaginary part of <r|e>.
        plus = [(1 + component) / 2 for component in coherence.as_real_imag()]
        counts = []
        for p in plus:
            if p.is_Rational:
                num, den = int(p.p), int(p.q)
                hits = sum(rng.randrange(den) < num for _ in range(SHOTS))
            else:
                threshold = float(p)
                hits = sum(rng.random() < threshold for _ in range(SHOTS))
            counts.append((hits, SHOTS - hits))
        rows.append({"moving_ports": ports, "route": case.name, "clock": case.schedule, "control": control,
                     "plus_probabilities_xy": list(map(str, plus)), "x_plus_minus": counts[0],
                     "y_plus_minus": counts[1]})
        return plus[0]

    weighted = {}
    for ports, cases in banks.items():
        for case in cases:
            bright = observe(ports, case, "native", case.coherence)
            key = (case.name, case.schedule)
            weighted[key] = weighted.get(key, 0) + weights[ports] * bright
    lower = (WEAK_DOWN, WEAK_DOWN)
    tree, = (c for c in banks[lower] if (c.name, c.schedule) == ("tree", "stopped"))
    observe(lower, tree, "retained_origin_marker", tree.coherence * tree.marked_overlap)
    observe(lower, tree, "added_path_minus", -tree.coherence)
    observe(lower, tree, "added_path_i", sp.I * tree.coherence)
    observe(None, blank, "empty_material", blank.coherence)
    proportions = 2 * len(rows)  # The minus port is the complement of the same shot.
    require(2 * proportions * exp(-2 * SHOTS * float(HALF_WIDTH)**2) < 0.01,
            "The simultaneous count resolution exceeds its one-percent tail budget")
    return {"preparation": "Stratified fresh simulated copies for each measured two-source herald",
            "controller": "Balanced coherent paths, source collars held common, route record erased. "
                          "The pointer compares the booked swap amplitudes on both arms. "
                          "Each free field step uses the unsigned basis permutation.",
            "shots_per_basis_and_panel": SHOTS, "seed": METER_SEED, "simultaneous_proportions": proportions,
            "hoeffding_absolute_half_width": str(HALF_WIDTH), "joint_tail_bound": "<1/100",
            "unconditional_native_x_plus": [{"route": name, "clock": clock, "probability": str(p)}
                                            for (name, clock), p in weighted.items()], "panels": rows}


def result():
    chart = aperture()
    _, flux, refs = _source_input(chart)
    columns = _columns(chart, flux)
    branch_weights = dict.fromkeys(HERALDS, Fraction())
    outcomes = []
    for first, second in product(*columns):
        pair = (first, second)
        herald = tuple((term.left, term.right)[edge.index(donor)]
                       for term, edge, (donor, _) in zip(pair, SOURCES, STAGING, strict=True))
        amplitude = Fraction(first.amplitude * second.amplitude)
        branch_weights[herald] += amplitude**2
        outcomes.append({"moving_ports": herald, "collars": (first.collar, second.collar),
                         "amplitude": str(amplitude)})
    require(sum(branch_weights.values()) == 1, "Native birth columns lost probability")
    birth = [{"edge": edge, "archive_rank_receipts_outward": chart.gateways[edge],
              "moving_endpoint": donor, "held_endpoint": edge[1-edge.index(donor)]}
             for edge, (donor, _) in zip(SOURCES, STAGING, strict=True)]
    controls = []
    banks = {}
    for herald, weight in branch_weights.items():
        stocks, field = prepare(chart, herald)
        cases = (native_cases() if herald == (WEAK_DOWN, WEAK_DOWN) else
                 tuple(case for schedule in SCHEDULES for case in _measure(chart, stocks, field, schedule)))
        banks[herald] = cases
        controls.append({"moving_ports": herald, "held_ports": tuple(stocks[b["held_endpoint"]] for b in birth),
                         "probability": str(weight), "sharp_overlaps": [c.sharp_overlap for c in cases]})
    blanks = tuple(case for schedule in SCHEDULES for case in _measure(
        chart, dict.fromkeys(chart.sites, VACANT), ElectricField(chart.edges, faces=chart.faces),
        schedule, blank=True))
    words = route_words()
    stocks, field = prepare(chart)
    tagged = {name: replay(chart, stocks, field, word, 0) for name, word in words.items()}
    command_edges = sorted({tuple(sorted(edge)) for word in (*words.values(), STAGING) for edge in word})
    return {"aperture_sha256": APERTURE_SHA256, "sites_edges_faces": [len(chart.sites), len(chart.edges), len(chart.faces)],
            "ring": RING, "spur": SPUR, "sources": birth, "staging": STAGING, "six_fixed_colour_references": refs,
            "sharp_source_outcomes": outcomes, "routes": words,
            "commanded_edges_archive_rank_receipts_outward": [[*e, *chart.gateways[e]] for e in command_edges],
            "native_free_clock": "1/3", "free_updates_after_each_command": SCHEDULES,
            "lower_lower_currents": {name: {"moving_origin_indices": arm.moving_origins,
                                            "flux_changes_in_donor_orientation": list(map(str, arm.currents)),
                                            "origin_marker_destinations": arm.destinations}
                                     for name, arm in tagged.items()},
            "cases": [{"name": c.name, "schedule": c.schedule, "output": _vector_receipt(chart, c.displacement),
                       "input": _vector_receipt(chart, c.input_displacement), "sharp_overlap": c.sharp_overlap,
                       "retained_origin_marker_overlap": c.marked_overlap}
                      for c in native_cases()],
            "both_measured_source_ports": controls, "blank_sharp_overlaps": [c.sharp_overlap for c in blanks],
            "path_meter": path_meter(banks, branch_weights,
                                     next(c for c in blanks if (c.name, c.schedule) == ("tree", "stopped")))}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = result()
    if args.verify:
        require(matches(HERE / "exchange-routes.json", output), "Different two-source exchange records")
        print("Verified two native births, all sixteen source columns and clock-matched exchange records.")
    elif args.write:
        (HERE / "exchange-routes.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(output, indent=2))
