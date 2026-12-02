"""Compose booked vertex programmes and native address routes on one accepted tape."""

from collections import Counter, deque
from itertools import combinations
import json
from pathlib import Path
import sys

import sympy as sp

from defect_particle_classes.exact import (
    HALF, ONE, PHI, PHI_INV, Q5, QMINUS, QONE, ZERO, apply3, binary_icosahedral,
    det3, qgalois, qmul, rotation,
)
from model.executable_model.carrier import CELL_SEAMS, cell, federation

from .current_epoch import exact, oriented_cell_frames
from .program_turn import bank_survival
from .rechart_control import (
    check_spin_covariance, code_rotation, exact_value, half_turn_records, pauli_turn,
)
from .running_clock import material_rate


PORTS = tuple(range(12))
GATEWAY = (1, 82)
REFERENCE_SEAM = (3, 48)
THETA = "2*pi/5"


def exact_coordinates(frame):
    points = []
    for port in PORTS:
        point = []
        for value in frame[:, port]:
            a, b = sp.expand(value).as_coeff_Add()
            point.append(Q5(a, b / sp.sqrt(5)))
        points.append(tuple(point))
    return tuple(points)


def programme_pair(vertex, conjugate):
    """Port p at theta, then its opposite at -theta, on the returned code."""
    # P(p)-P(-p) = -i [v/|v|]_x and Q(p)-Q(-p) = (w/|w|)·sigma.
    # Each pair of antipodal projectors is orthogonal, so the turns commute.
    x, y, z = vertex
    skew = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    cosine, golden = exact_value(PHI_INV * HALF), exact_value(PHI)
    length_sq = sp.expand(vertex.dot(vertex))
    weak_length_sq = sp.expand(conjugate.dot(conjugate))
    sine_sq = (5 + sp.sqrt(5)) / 8
    assert sp.expand((1 - cosine**2) - sine_sq) == 0
    assert sp.expand(length_sq / 4 - sine_sq) == 0
    assert sp.expand(golden**2 * weak_length_sq / 4 - sine_sq) == 0
    colour = sp.eye(3) + (cosine - 1) * (sp.eye(3) - vertex * vertex.T / length_sq) + skew / 2
    weak = cosine * sp.eye(2) - sp.I * golden / 2 * pauli_turn(conjugate)
    return sp.diag(colour, weak)


def seam_path(departure, destination, excluded=()):
    paths = {departure: ()}
    pending = deque([departure])
    neighbours = cell().neighbours
    while pending and destination not in paths:
        source = pending.popleft()
        for port in neighbours[source]:
            if port not in paths and tuple(sorted((source, port))) not in excluded:
                paths[port] = (*paths[source], (source, port))
                pending.append(port)
    if destination not in paths:
        raise ValueError(f"No available seam path from {departure} to {destination}")
    return paths[destination]


def addressed_route(permutation, excluded=()):
    """Fix each enrolled destination using adjacent native transpositions."""
    location_to_stock = list(PORTS)
    seams = []
    for stock, destination in enumerate(permutation):
        departure = location_to_stock.index(stock)
        if departure != destination:
            path = seam_path(departure, destination, excluded)
            for a, b in (*path, *path[-2::-1]):
                location_to_stock[a], location_to_stock[b] = location_to_stock[b], location_to_stock[a]
                seams.append((a, b))
    assert tuple(location_to_stock.index(stock) for stock in PORTS) == permutation
    return seams


def transported_ports(word):
    positions = list(PORTS)
    for a, b in word:
        assert tuple(sorted((a, b))) in CELL_SEAMS
        positions[a], positions[b] = positions[b], positions[a]
    return tuple(positions.index(stock) for stock in PORTS)


def shortest_booking_words(lifts, ports=PORTS):
    words = {QONE: ()}
    pending = deque([QONE])
    while pending:
        before = pending.popleft()
        for port in ports:
            after = qmul(lifts[port], before)
            if after not in words:
                words[after] = (*words[before], port)
                pending.append(after)
    assert set(words) == set(binary_icosahedral())
    return words


def follow_sharp_port(source, swaps):
    for a, b in swaps:
        if source == a:
            source = b
        elif source == b:
            source = a
    return source


def compare_closed_word(word, lifts, maps, routes, inward, total_slots, installed_turns):
    """Keep all first refusals and a complete held-reference read on returned stock."""
    route = [edge for port in word for edge in routes[port]]
    assert transported_ports(route) == PORTS
    product = QONE
    observed = exact(sp.eye(5))
    active = GATEWAY[0]
    visits = []
    for port in word:
        product = qmul(lifts[port], product)
        observed = exact(installed_turns[port]) * observed
        entry = (*inward[active], GATEWAY)
        assert follow_sharp_port(active, entry) == GATEWAY[1]
        returned = follow_sharp_port(GATEWAY[1], reversed(entry))
        destination = follow_sharp_port(returned, routes[port])
        assert returned == active and destination == maps[port][active]
        visits.append({"departure": active, "programme_at": GATEWAY[1], "arrival": destination})
        active = destination
    assert active == GATEWAY[0]
    reference_approach = inward[REFERENCE_SEAM[0]]
    assert follow_sharp_port(REFERENCE_SEAM[0], reference_approach) == active
    assert follow_sharp_port(active, reversed(reference_approach)) == REFERENCE_SEAM[0]
    assert all(REFERENCE_SEAM[1] not in edge for edge in (*route, *reference_approach, GATEWAY))
    assert product == QMINUS
    assert observed == exact(code_rotation(product))
    readout = sp.simplify(sp.Abs(sp.trace(observed.to_Matrix()) / 5)**2)
    assert readout == sp.Rational(1, 25)
    programme_order, _ = half_turn_records(observed.to_Matrix(), sp.eye(5))
    idle_order, _ = half_turn_records(sp.eye(5), sp.eye(5))
    assert programme_order == {"return": "0", "swap": "1"}
    assert idle_order == {"return": "1", "swap": "0"}

    # The reduced stock of the held maximally entangled pair is I/5, and
    # every full returned bank preserves it. Count each possible first refusal.
    x = sp.Symbol("x", nonnegative=True)
    banks = 4 * len(word)
    previous = sp.Integer(1)
    refused = []
    for bank in range(banks):
        for stage in range(1, 6):
            after = x**(4 * bank) * bank_survival(x, stage)
            refused.append(sp.factor_terms(previous - after))
            previous = after
    assert previous == x**(4 * banks)
    assert sp.expand(sum(refused, previous)) == 1
    assert sp.expand(exact_value(PHI * HALF)**2 - (3 + sp.sqrt(5)) / 8) == 0
    elapsed = len(word) * total_slots
    return {
        "word": word,
        "native_address_swaps_after_gateway_returns": route,
        "observed_gateway_custody_and_chart_arrivals_on_success": visits,
        "final_observed_addresses": PORTS,
        "elapsed_pi_units_with_clock_padding": elapsed,
        "common_hand_angle": str(sp.expand(2 * material_rate() * elapsed * sp.pi)),
        "x": "(3+sqrt(5))/8",
        "raw_completion_weight": str(previous),
        "max_entangled_cohort_raw_first_refusal_weights_in_booking_order": list(map(str, refused)),
        "same_tape_idle_conditional_held_match_and_complement": ["1", "0"],
        "programme_conditional_held_match_and_complement": ["1/25", "24/25"],
        "programme_raw_held_match_and_complement": [str(previous * readout), str(previous * (1-readout))],
        "idle_raw_held_match_and_complement": [str(previous), "0"],
        "balanced_colour_weak_held_reference": {
            "split_and_reunion_seam": REFERENCE_SEAM,
            "active_arm_approach": reference_approach,
            "total_central_charge": -1,
            "same_tape_idle_conditional_match_and_complement": ["1", "0"],
            "programme_conditional_match_and_complement": ["0", "1"],
            "raw_refusal_any_stage": str(1 - previous),
            "idle_raw_match_and_complement": [str(previous), "0"],
            "programme_raw_match_and_complement": ["0", str(previous)],
        },
    }


def run():
    frame, conjugate = oriented_cell_frames()
    vertices = exact_coordinates(frame)
    points = {v: p for p, v in enumerate(vertices)}
    antipodes = tuple(points[tuple(-x for x in v)] for v in vertices)
    # The positive 72-degree real rotation is q. The actual programme
    # gives its lift -q, with the weak block fixed by the conjugate frame.
    lifts = tuple((-PHI * HALF, *(-PHI_INV * HALF * x for x in v)) for v in vertices)
    maps = tuple(tuple(points[apply3(rotation(q), v)] for v in vertices) for q in lifts)
    edges = {tuple(sorted(edge)) for edge in CELL_SEAMS}
    golden_edges = set()
    for a, b in combinations(PORTS, 2):
        distance_squared = sum(
            ((x-y)*(x-y) for x, y in zip(vertices[a], vertices[b], strict=True)), ZERO,
        )
        if distance_squared == Q5(4):
            golden_edges.add((a, b))
    assert golden_edges == edges
    outward_faces = set()
    for a, b, c in cell().faces():
        if det3((vertices[a], vertices[b], vertices[c])).sign() < 0:
            b, c = c, b
        outward_faces.update(((a, b, c), (b, c, a), (c, a, b)))
    assert len(outward_faces) == 60
    for port, permutation in enumerate(maps):
        assert det3(rotation(lifts[port])) == ONE
        assert {tuple(sorted((permutation[a], permutation[b]))) for a, b in edges} == edges
        assert {tuple(permutation[p] for p in face) for face in outward_faces} == outward_faces
        weak_rotation = rotation(qgalois(lifts[port]))
        assert all(apply3(weak_rotation, qgalois(v)) == qgalois(vertices[permutation[p]])
                   for p, v in enumerate(vertices))
        assert qmul(lifts[port], lifts[antipodes[port]]) == QONE
    # Spin conjugation transforms the weak projectors. Proper rotations
    # transform the circular colour projectors, so these are D_p covariances.
    check_spin_covariance()
    turns = tuple(programme_pair(frame[:, p], conjugate[:, p]) for p in PORTS)
    assert all(exact(turn) == exact(code_rotation(q)) for turn, q in zip(turns, lifts, strict=True))

    routes = [addressed_route(permutation) for permutation in maps]
    assert all(len(route) % 2 == 0 for route in routes)
    address_slots = max(map(len, routes))
    for route in routes:
        route.extend([CELL_SEAMS[0]] * (address_slots - len(route)))
    assert tuple(map(transported_ports, routes)) == maps
    hardware = federation(0)
    assert GATEWAY in hardware.external and REFERENCE_SEAM in hardware.external
    programme_neighbour = min(port for port in hardware.neighbours[GATEWAY[1]] if port // 12 == GATEWAY[1] // 12)
    assert REFERENCE_SEAM[1] != programme_neighbour
    inward = [seam_path(port, GATEWAY[0]) for port in PORTS]
    approach_slots = max(map(len, inward))
    total_slots = 2 * (approach_slots + 1) + 20 + address_slots
    for p, permutation in enumerate(maps):
        for departure in PORTS:
            entry = (*inward[departure], GATEWAY)
            assert follow_sharp_port(departure, entry) == GATEWAY[1]
            returned = follow_sharp_port(GATEWAY[1], reversed(entry))
            assert returned == departure
            assert follow_sharp_port(returned, routes[p]) == permutation[departure]

    words = shortest_booking_words(lifts)
    chart_degrees = Counter(tuple(points[apply3(rotation(q), v)] for v in vertices) for q in words)
    assert len(chart_degrees) == 60 and set(chart_degrees.values()) == {2}
    reduced_ports = (2, 6)
    for lift in lifts:
        power = QONE
        for _ in range(5):
            power = qmul(lift, power)
        assert lift != QONE and power == QONE
    reduced_words = shortest_booking_words(lifts, reduced_ports)
    assert set(reduced_words) == set(words)
    assert {apply3(rotation(q), vertices[reduced_ports[0]]) for q in reduced_words} == set(vertices)
    protected = ((0, 1),)
    protected_routes = {port: addressed_route(maps[port], protected) for port in reduced_ports}
    protected_visits = [seam_path(source, GATEWAY[0], protected) for source in PORTS]
    protected_address_slots = max(map(len, protected_routes.values()))
    protected_approach_slots = max(map(len, protected_visits))
    blank_padding_edge = next(edge for edge in CELL_SEAMS if edge not in protected)
    for port, route in protected_routes.items():
        padding_slots = protected_address_slots - len(route)
        assert padding_slots % 2 == 0
        route.extend([blank_padding_edge] * padding_slots)
        assert transported_ports(route) == maps[port]
        for source, visit in enumerate(protected_visits):
            entry = (*visit, GATEWAY)
            assert all(tuple(sorted(edge)) not in protected for edge in (*entry, *route))
            assert follow_sharp_port(source, entry) == GATEWAY[1]
            assert follow_sharp_port(GATEWAY[1], reversed(entry)) == source
            assert follow_sharp_port(source, route) == maps[port][source]
    half_turn = reduced_words[(ZERO, ONE, ZERO, ZERO)]
    return {
        "distinct_vertex_bookings": len(lifts),
        "vertex_rotation_angles": THETA,
        "address_recharts_reached": len(chart_degrees),
        "code_lifts_reached": len(words),
        "longest_shortest_word_in_vertex_bookings": max(map(len, words.values())),
        "actual_gateway": GATEWAY,
        "programme_contact_in_receiving_cell": (GATEWAY[1], programme_neighbour),
        "seam_swaps_before_gateway_by_sharp_source": inward,
        "slots_per_approach_with_clock_padding": approach_slots,
        "checked_source_port_and_booking_pairs": len(PORTS)**2,
        "rechart_bookings": [
            {
                "positive_programme_port": p,
                "negative_programme_port": antipodes[p],
                "admitted_address_swaps_after_returns": routes[p],
                "observed_address_map": maps[p],
                "elapsed_pi_units": total_slots,
                "return_weight": "x**16",
            }
            for p in PORTS
        ],
        "double_half_turn": compare_closed_word(half_turn + half_turn, lifts, maps, routes, inward, total_slots, turns),
        "minimum_menu_of_fixed_vertex_bookings": {
            "ports": reduced_ports,
            "order_of_each_single_booking": 5,
            "address_recharts_reached": len(chart_degrees),
            "code_lifts_reached": len(reduced_words),
            "longest_shortest_word_in_vertex_bookings": max(map(len, reduced_words.values())),
            "ports_reached_from_tunable_port_by_recharting": len(vertices),
        },
        "sharp_port_routes_avoiding_protected_repair_collar": {
            "protected_collars": protected,
            "visits_to_gateway_by_source_port": protected_visits,
            "rechart_swaps_by_booked_port": protected_routes,
            "checked_sharp_port_and_booking_pairs": len(PORTS) * len(reduced_ports),
            "padded_approach_slots": protected_approach_slots,
            "elapsed_pi_units_per_booking": 2 * (protected_approach_slots + 1) + 20 + protected_address_slots,
        },
    }


if __name__ == "__main__":
    records = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--check"]:
        assert records == Path(__file__).with_name("overlap_rechart_records.json").read_text()
    else:
        print(records, end="")
