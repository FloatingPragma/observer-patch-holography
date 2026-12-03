"""Compare matched charge routes and conserved electric periods on the Level 202 camera."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

import networkx as nx

from ...electric import CHARGE_THIRDS, DOUBLE, ElectricField, VACANT, repair_terms, swap_term
from ..receipts import matches
from ..row_04.local_visibility import aperture, compensated_input
from ..row_04.phase_domain import APERTURE_SHA256, require
from .voltage import calibrate
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP


HERE = Path(__file__).resolve().parent
SOURCE, PARTNER = 1557803337, 1557806214
STEM = (SOURCE, 1557803342, 1557803330, 1557803331, 1557803328, 1557803840, 1557803648)
CONTROL_FACE = (1557803328, 1557803331, 1557803330, 1557806209, 1557806211, 1557806208)
FREE_WAITS = (0, 1, 3, 7)


def around(rim):
    return tuple(zip(rim, rim[1:] + rim[:1], strict=True))


def edge(a, b):
    return (a, b) if a < b else (b, a)


def oriented(rim, start):
    rim = tuple(rim)
    i = rim.index(start)
    cycle = rim[i:] + rim[:i]
    return min(cycle, cycle[:1] + cycle[:0:-1])


def bare_rim(chart):
    opened = {edge(a, b) for f in chart.faces for a, b in around(f)}
    seams = [e for e in chart.edges if e not in opened]
    graph = nx.Graph()
    graph.add_nodes_from(chart.sites)
    graph.add_edges_from(seams)
    cycles = nx.cycle_basis(graph)
    require(len(cycles) == 1, "The seams untouched by face updates lack a unique independent circuit")
    rim = oriented(cycles[0], STEM[-1])
    require(len(rim) == 10 and all(edge(a, b) not in opened for a, b in around(rim)),
            "The ten-station detector contains an active face seam")
    return rim, len(seams)


def prepare(chart, detector, stock, background):
    rank, left_word, right_word, outward = chart.gateways[SOURCE, PARTNER]
    require((rank, left_word, right_word, outward) == (2, 18, 24, 0), "Different primary source")
    reserved = set(STEM) | set(detector) | set(CONTROL_FACE) | {PARTNER}
    stocks, flux, references = compensated_input(chart, SOURCE, reserved)
    require((stocks[SOURCE], stocks[PARTNER]) == (DOUBLE, VACANT), "Wrong sharp input orientation")
    for a, b in around(detector):
        flux[edge(a, b)] += background if a < b else -background
    terms = repair_terms(DOUBLE, VACANT, flux[SOURCE, PARTNER])
    sector = [t for t in terms if t.left == stock]
    require(len({t.collar for t in sector}) == 2 and sum(t.amplitude**2 for t in sector) == Fraction(1, 2),
            "Wrong herald weight or collar multiplicity")
    term = sector[0]
    require(all((t.left, t.right, t.flux) == (term.left, term.right, term.flux) for t in sector),
            "The two collar records give different fields on the selected charge branch")
    field = ElectricField(chart.edges, flux, faces=chart.faces)
    field.apply_term(SOURCE, PARTNER, term)
    stocks[SOURCE], stocks[PARTNER] = term.left, term.right
    divergence = field.divergence()
    require(all(divergence.get(p, 0) == CHARGE_THIRDS[s] for p, s in stocks.items()), "Wrong birth budget")
    return stocks, field, references


def calendar(stem, rim, direction):
    """Matched clocks bring the same stock to the circuit and back."""
    approach = list(zip(stem, stem[1:]))
    if direction == 0:
        circuit = [None] * len(rim)
    else:
        require(direction in (-1, 1), "Unknown route orientation")
        circuit = list(around(rim if direction == 1 else rim[:1] + rim[:0:-1]))
    return approach + circuit + [(b, a) for a, b in reversed(approach)]


def advance(field, stocks, move, stock):
    if move is not None:
        a, b = move
        require(stocks[a] == stock and stocks[b] == VACANT, "Booked move crosses another occupied stock")
        t = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, t)
        stocks[a], stocks[b] = t.left, t.right
    field.step()


def compare(chart, detector, stem, rim, direction, stock=WEAK_DOWN, background=0):
    stocks, field, references = prepare(chart, detector, stock, background)
    parked, baseline, _ = prepare(chart, detector, stock, background)
    launch = stocks.copy()
    route = calendar(stem, rim, direction)
    waits = calendar(stem, rim, 0)
    # Each differential field step adds C times the magnetic word divided by three.
    # Summing these face coefficients measures the exact curl contribution to E.
    integrated = dict.fromkeys(chart.faces, Fraction())
    for move, control in zip(route, waits, strict=True):
        advance(field, stocks, move, stock)
        advance(baseline, parked, control, stock)
        for f in chart.faces:
            integrated[f] += (field._magnetic[f] - baseline._magnetic[f]) / Fraction(3)
    require(stocks == parked == launch, "The arms ended with different material records")
    charge = {p: CHARGE_THIRDS[s] for p, s in stocks.items()}
    for arm in (field, baseline):
        measured = arm.divergence()
        require(all(measured.get(p, 0) == q for p, q in charge.items()), "An enclosed charge changed")

    weight = -direction * CHARGE_THIRDS[stock]
    expected = Counter()
    for a, b in around(rim):
        expected[edge(a, b)] += weight if a < b else -weight
    for f, coefficient in integrated.items():
        if coefficient:
            for a, b in around(f):
                expected[edge(a, b)] += coefficient if a < b else -coefficient
    require(all(field.read(a, b) - baseline.read(a, b) == expected[a, b] for a, b in chart.edges),
            "The terminal electric readings disagree with booked currents and face services")

    readings = []
    for tick in range(max(FREE_WAITS) + 1):
        if tick in FREE_WAITS:
            active = [field.read(a, b) for a, b in around(detector)]
            reference = [baseline.read(a, b) for a, b in around(detector)]
            differences = [x - y for x, y in zip(active, reference, strict=True)]
            expected_shift = weight if rim == detector else 0
            require(differences == [expected_shift] * len(detector), "Wrong signed detector period")
            electric_changes = sum(field.read(a, b) != baseline.read(a, b) for a, b in chart.edges)
            magnetic_changes = sum(field._magnetic[f] != baseline._magnetic[f] for f in chart.faces)
            if rim == detector:
                require(electric_changes == sum(map(bool, differences)) and magnetic_changes == 0,
                        "A nonlocal word distinguishes the arms outside the detector")
            if tick == 0:
                # Each orientation is named by the ordered detector in the deposit.
                terminal = {"routed": list(map(str, active)), "parked": list(map(str, reference))}
            readings.append({"free_updates": tick, "routed_period_thirds": str(sum(active)),
                             "parked_period_thirds": str(sum(reference)),
                             "different_electric": electric_changes, "different_magnetic": magnetic_changes,
                             "rim_quadratic_excess_thirds_squared": str(sum(
                                 (x*x - y*y) / Fraction(2) for x, y in zip(active, reference, strict=True)))})
        if tick < max(FREE_WAITS):
            field.step()
            baseline.step()
    return {"branch_at_source": stock, "branch_probability": "1/2", "booked_clock_ticks": len(route),
            "direction": direction, "prepared_common_rim_field_thirds": background,
            "colour_references": references, "terminal_detector_thirds": terminal, "readings": readings}


def opened_rim_control(chart, rim, terminal):
    """Commission a ten-seam face after reunion on a copy of the measured field difference."""
    shifts = [Fraction(x) - Fraction(y) for x, y in zip(terminal["routed"], terminal["parked"], strict=True)]
    field = ElectricField(chart.edges, dict(zip(around(rim), shifts, strict=True)), faces=(*chart.faces, rim))
    require(all(q == 0 for q in field.divergence().values()), "The route control changed the source charge")
    field.step()
    return {"period_after_one_tick_thirds": str(sum(field.read(a, b) for a, b in around(rim))),
            "magnetic_on_added_face": str(field._magnetic[rim])}


def voltage_control(chart, rim, forward, reverse):
    """Commission a two-terminal voltage comparison on the connected camera component."""
    graph = nx.Graph()
    graph.add_edges_from(chart.edges)
    a, b = rim[:2]
    component = graph.subgraph(nx.node_connected_component(graph, a))
    phi = calibrate(component, a, b)

    def closed_voltage(panel):
        terminal = panel["terminal_detector_thirds"]
        shifts = [Fraction(x) - Fraction(y) for x, y in zip(terminal["routed"], terminal["parked"], strict=True)]
        # compare() checks every off-rim electric difference is zero on these arms.
        return sum((phi[p] - phi[q]) * delta for (p, q), delta in zip(around(rim), shifts, strict=True))

    terminals = [closed_voltage(arm) for arm in (forward, reverse)]
    require(terminals == [0, 0], "The calibrated voltage counts a closed circulation")
    stocks, field, _ = prepare(chart, rim, WEAK_DOWN, 0)
    reference, baseline, _ = prepare(chart, rim, WEAK_DOWN, 0)
    for move in zip(STEM, STEM[1:]):
        advance(field, stocks, move, WEAK_DOWN)
        advance(baseline, reference, move, WEAK_DOWN)
    # One arm moves across the detector seam. The other catches up, then the
    # first moves back. Each booking or wait includes one native field step.
    open_reads = []
    for move, control in (((a, b), None), (None, (a, b)), ((b, a), None)):
        advance(field, stocks, move, WEAK_DOWN)
        advance(baseline, reference, control, WEAK_DOWN)
        open_reads.append(sum((phi[p] - phi[q]) * (field.read(p, q) - baseline.read(p, q))
                              for p, q in component.edges))
    forecast = 3 * (phi[a] - phi[b])
    require(forecast > 0 and open_reads == [forecast, 0, -forecast],
            "The two-terminal voltage misses a signed open transfer")
    return {"terminal_stations": [a, b], "component_owners": len(component),
            "closed_forward_and_reverse_thirds": list(map(str, terminals)),
            "open_forward_matched_open_reverse_thirds": list(map(str, open_reads))}


def result():
    chart = aperture()
    detector, bare = bare_rim(chart)
    require(CONTROL_FACE in chart.faces, "Contractible control must be an opened face")
    control = oriented(CONTROL_FACE, STEM[2])
    forward = compare(chart, detector, STEM, detector, 1)
    reverse = compare(chart, detector, STEM, detector, -1)
    return {"aperture_sha256": APERTURE_SHA256, "owners": len(chart.sites), "enrolled_seams": len(chart.edges),
            "enrolled_hexagons": len(chart.faces), "seams_outside_all_open_faces": bare,
            "source_partner": [SOURCE, PARTNER], "primary_rank": 2, "archived_outward_thirds": 0,
            "approach": STEM, "oriented_detector": detector, "contractible_control": control,
            "charged_forward": forward,
            "charged_reverse": reverse,
            "neutral_forward": compare(chart, detector, STEM, detector, 1, WEAK_UP),
            "filled_face": compare(chart, detector, STEM[:3], control, 1),
            "biased_forward": compare(chart, detector, STEM, detector, 1, background=1),
            "biased_reverse": compare(chart, detector, STEM, detector, -1, background=1),
            "two_terminal_voltage_control": voltage_control(chart, detector, forward, reverse),
            "added_ten_seam_face_control": opened_rim_control(chart, detector, forward["terminal_detector_thirds"])}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = result()
    if args.verify:
        require(matches(HERE / "route-memory.json", output), "Different closed-route detector records")
        print("Verified both route orientations, the neutral and filled-face controls, and the biased meter.")
    else:
        print(json.dumps(output, indent=2))
