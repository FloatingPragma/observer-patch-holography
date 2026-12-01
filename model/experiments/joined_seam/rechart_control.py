"""Exact chart and phase records for the declared binary lift of the joined code."""

from collections import Counter, deque
import json

import sympy as sp

from defect_particle_classes.exact import (
    GENERATORS, ONE, PHI, QMINUS, QONE, ZERO, apply3, binary_icosahedral, det3,
    icosahedron, qgalois, qmul, rotation,
)
from model.executable_model.carrier import CELL_SEAMS, cell, isomorphism

from .replay import outcome_weights


PAULI = (
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -sp.I], [sp.I, 0]]),
    sp.diag(1, -1),
)


def chart_permutations(group):
    vertices, edges, faces = icosahedron()
    chart = isomorphism(CELL_SEAMS, edges)
    assert chart is not None
    by_vertex = {vertex: i for i, vertex in enumerate(vertices)}
    by_chart_vertex = {vertex: port for port, vertex in enumerate(chart)}
    oriented_faces = {
        f[offset:] + f[:offset] for f in faces for offset in range(len(f))
    }
    canonical_edges = {tuple(sorted(edge)) for edge in CELL_SEAMS}
    second_vertices = [qgalois(vertex) for vertex in vertices]
    permutations = {}
    for q in group:
        matrix = rotation(q)
        assert det3(matrix) == ONE
        image = tuple(by_vertex[apply3(matrix, v)] for v in vertices)
        assert all(tuple(image[i] for i in face) in oriented_faces for face in faces)
        permutation = tuple(by_chart_vertex[image[i]] for i in chart)
        assert {tuple(sorted((permutation[a], permutation[b]))) for a, b in CELL_SEAMS} == canonical_edges
        second_matrix = rotation(qgalois(q))
        assert all(apply3(second_matrix, v) == second_vertices[image[i]]
                   for i, v in enumerate(second_vertices))
        permutations[q] = permutation

    degrees = Counter(permutations.values())
    assert len(degrees) == 60 and set(degrees.values()) == {2}
    assert all(permutations[q] == permutations[tuple(-c for c in q)] for q in group)
    assert {q for q, chart in permutations.items() if chart == tuple(range(12))} == {QONE, QMINUS}
    return permutations, tuple(vertices[i] for i in chart)


def shortest_words(group):
    """Build words using the two declared lift controls, applied left to right."""
    words = {QONE: ()}
    queue = deque([QONE])
    while queue:
        current = queue.popleft()
        for i, generator in enumerate(GENERATORS):
            following = qmul(generator, current)
            if following not in words:
                words[following] = (*words[current], i)
                queue.append(following)
    assert words.keys() == set(group)
    return words


def lifted_word(word, permutations):
    lift = QONE
    charts = []
    for index, sign in word:
        generator = tuple(sign * c for c in GENERATORS[index])
        lift = qmul(generator, lift)
        charts.append(permutations[lift])
    return lift, charts


def exact_value(coefficient):
    return sp.Rational(coefficient.a) + sp.sqrt(5) * sp.Rational(coefficient.b)


def code_rotation(q):
    """R(q) on colour and the Galois-conjugate SU(2) lift on weak stock."""
    colour = sp.Matrix([[exact_value(c) for c in row] for row in rotation(q)])
    w, x, y, z = [exact_value(c) for c in qgalois(q)]
    weak = sp.Matrix([[w - sp.I * z, -y - sp.I * x], [y - sp.I * x, w + sp.I * z]])
    return sp.diag(colour, weak)


def pauli_turn(vector):
    return sum((coefficient * axis for coefficient, axis in zip(vector, PAULI, strict=True)), sp.zeros(2))


def check_spin_covariance():
    # It suffices to check all axes on the generators. Quaternion multiplication
    # and the Pauli multiplication rule compose these identities along any word.
    for q in GENERATORS:
        weak = code_rotation(q)[3:, 3:]
        rotation3 = rotation(qgalois(q))
        for i, axis in enumerate(PAULI):
            image = tuple(exact_value(row[i]) for row in rotation3)
            residual = weak * axis * weak.H - pauli_turn(image)
            assert residual.applyfunc(sp.simplify).is_zero_matrix


def programmed_half_turn_ports(vertices):
    """Check the simultaneous antipodal booking for the Gram-indexed H_p."""
    positives = ((ONE, PHI, ZERO), (ONE, -PHI, ZERO))
    headings = (*positives, *(tuple(-c for c in point) for point in positives))
    ports = [vertices.index(point) for point in headings]
    controls = []
    for heading in headings:
        p = sp.Matrix([exact_value(c) for c in heading])
        x, y, z = p
        skew = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        quadrupole = p * p.T - p.dot(p) * sp.eye(3) / 3
        weak = pauli_turn(tuple(exact_value(c) for c in qgalois(heading)))
        controls.append(sp.diag(-sp.I * skew / 2 + quadrupole + 2 * sp.eye(3), -weak / 4 - 3 * sp.eye(2)))
    sum_control = (controls[0] + controls[1] - controls[2] - controls[3]) / 2
    target = sp.diag(sp.Matrix([[0, 0, 0], [0, 0, sp.I], [0, -sp.I, 0]]), -PAULI[0] / 2)
    assert (sum_control - target).applyfunc(sp.simplify).is_zero_matrix
    assert (sp.I * sp.pi * target).exp() == code_rotation((ZERO, ONE, ZERO, ZERO))
    axes = [(*v, *qgalois(v)) for i, v in enumerate(vertices) if i < vertices.index(tuple(-c for c in v))]
    determinant = sp.simplify(sp.Matrix([[exact_value(c) for c in axis] for axis in axes]).det())
    assert len(axes) == 6 and determinant != 0
    return list(zip(ports, ("1/2", "1/2", "-1/2", "-1/2"), strict=True)), determinant


def native_half_turn(permutation):
    """Route the half-turn addresses by exact blank-collar pi seam swaps."""
    neighbours = cell().neighbours
    swaps = []
    for first, last in enumerate(permutation):
        assert permutation[last] == first
        if first >= last:
            continue
        # A palindromic path of transpositions exchanges only the endpoints.
        paths = {first: ()}
        queue = deque([first])
        while last not in paths:
            port = queue.popleft()
            for neighbour in neighbours[port]:
                if neighbour not in paths:
                    paths[neighbour] = (*paths[port], (port, neighbour))
                    queue.append(neighbour)
        path = paths[last]
        swaps.extend((*path, *path[-2::-1]))

    order = list(range(12))
    for left, right in swaps:
        order[left], order[right] = order[right], order[left]
    assert tuple(order.index(port) for port in range(12)) == permutation
    for left, right in swaps:
        order[left], order[right] = order[right], order[left]
    assert order == list(range(12))
    return swaps


def half_turn_records(active_turn, reference_turn):
    """Return the two ordered endpoint outcomes with a fixed-total-charge reader."""
    identity = sp.eye(2)
    swap = sp.Matrix([[0, 1], [1, 0]])
    split = (1 - sp.I) * (identity + sp.I * swap) / 2
    initial = sp.diag(1, 0)
    live = split * initial * split.H
    ordered = {"return": live, "swap": identity - live}
    colour = sp.eye(5)[:, 0]
    weak = (sp.eye(5)[:, 3] + sp.eye(5)[:, 4]) / sp.sqrt(2)

    def phase(turn, stock):
        scalar = (stock.H * turn * stock)[0]
        assert turn * stock == scalar * stock
        return scalar

    relative_action = sp.diag(
        phase(active_turn, colour) * phase(reference_turn, weak),
        phase(active_turn, weak) * phase(reference_turn, colour),
    )
    joint_copy = {}
    for order, effect in (("colour_at_a", initial), ("weak_at_a", identity - initial)):
        branch = relative_action * effect * live * effect * relative_action.H
        joint_copy[order] = outcome_weights(branch, ordered)
    return outcome_weights(relative_action * live * relative_action.H, ordered), joint_copy


def run():
    group = binary_icosahedral()
    permutations, vertices = chart_permutations(group)
    check_spin_covariance()
    simultaneous_booking, axis_determinant = programmed_half_turn_ports(vertices)
    words = shortest_words(group)
    half_turn = (ZERO, ONE, ZERO, ZERO)
    assert qmul(half_turn, half_turn) == QMINUS
    positive = tuple((i, 1) for i in words[half_turn])
    other = (*positive[:-1], (positive[-1][0], -1))
    double_lift, double_charts = lifted_word(positive + positive, permutations)
    return_lift, return_charts = lifted_word(positive + other, permutations)
    assert lifted_word(positive, permutations)[0] == half_turn
    assert double_charts == return_charts and double_charts[-1] == tuple(range(12))
    assert double_lift == QMINUS and return_lift == QONE

    forward = code_rotation(half_turn)
    identity = code_rotation(QONE)
    central = code_rotation(double_lift)
    assert forward * forward == central and code_rotation(return_lift) == identity
    assert forward.det() == central.det() == 1
    assert central == sp.diag(1, 1, 1, -1, -1)
    repeated, copied = half_turn_records(central, identity)
    opposite_lift, _ = half_turn_records(identity, identity)
    both_ends, _ = half_turn_records(central, central)
    native_swaps = native_half_turn(permutations[half_turn])
    # Each exact pi dwell transfers the attached stock unchanged. The two
    # address sweeps therefore leave the whole carried code as identity.
    native_returns, _ = half_turn_records(identity, identity)
    assert repeated == {"return": "0", "swap": "1"}
    assert opposite_lift == both_ends == {"return": "1", "swap": "0"}
    assert all(records == {"return": "1/4", "swap": "1/4"} for records in copied.values())
    return {
        "proper_address_maps": len(set(permutations.values())),
        "declared_binary_lifts": len(group),
        "longest_two_generator_word": max(map(len, words.values())),
        "turn_control_definitions": [
            "triangle quaternion (1+i+j+k)/2",
            "vertex quaternion (phi+phi_inverse*i+j)/2",
        ],
        "half_turn_booking_word": positive,
        "opposite_half_turn_booking_word": other,
        "simultaneous_gram_turn_weights_at_exposure_pi": simultaneous_booking,
        "antipodal_colour_and_weak_axis_determinant": str(axis_determinant),
        "common_address_tape_of_both_two_turn_arms": double_charts,
        "repeated_lift_central_signs": [int(central[i, i]) for i in range(5)],
        "native_pi_seam_swaps_per_half_turn": native_swaps,
        "terminal_ordered_records": {
            "repeated_lift_on_active_end": repeated,
            "opposite_lift_on_second_booking": opposite_lift,
            "repeated_lift_on_both_ends": both_ends,
            "two_native_stock_blind_pi_swap_sweeps": native_returns,
            "repeated_lift_after_endpoint_sector_copy": copied,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
