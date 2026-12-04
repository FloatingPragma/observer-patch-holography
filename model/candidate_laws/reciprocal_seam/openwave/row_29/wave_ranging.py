"""Receive the same released magnetic pulse in both directions across a face tripod."""

import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import simplify, sqrt

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, require
from .camera_pulse import SOURCE, load_chart, signed_incidence
from .finite_pulse import STEP, sides
from .wave_observability import component_gram

OUT = Path(__file__).with_name("wave-ranging.json")
WAITS = 8
THRESHOLDS = (Fraction(0), Fraction(1, 9), Fraction(1, 3), Fraction(1))
# Baseline order is OA, OB, OC, AB, AC and the held BC.
PAIRS = tuple(combinations(range(4), 2))


def face_tripods(faces, origin):
    """Select all three nonadjacent leaves of a common face before taking readings."""
    component, gram = component_gram(faces, origin)
    graph = nx.Graph()
    graph.add_nodes_from(component)
    for incident in signed_incidence(faces).values():
        if len(incident) == 2:
            (i, _), (j, _) = incident
            graph.add_edge(i, j)
    distance = nx.single_source_shortest_path_length(graph, origin)
    rows = sorted((distance[i], i, *leaves) for i in component
                  for leaves in combinations(sorted(graph[i]), 3)
                  if all(not graph.has_edge(a, b) for a, b in combinations(leaves, 2)))
    return component, gram, rows


def magnetic_words(gram):
    """Exact impulse matrix B_n for initial E=3 C_s, B=0 in electric thirds."""
    # The integer recurrence stores 9**(n-1) B_n. The absolute row sum
    # of 18 I - K is at most 18 here. The conservative bound below includes
    # the 81 term in each update and keeps every intermediate inside int64.
    advance = 18 * np.eye(len(gram), dtype=np.int64) - gram
    norm = int(np.max(np.sum(abs(advance), axis=1)))
    require(int(np.max(abs(gram))) * (norm + 81) ** (WAITS - 1) < np.iinfo(np.int64).max,
            "The exact scaled recurrence exceeds its integer range")
    previous, current = np.zeros_like(gram), -gram
    words = [current]
    for _ in range(1, WAITS):
        previous, current = current, advance @ current - 81 * previous
        require(np.array_equal(current, current.T), "A signed reciprocal arrival differs")
        words.append(current)
    return words


def arrival(words, threshold):
    """First nonzero contrast or first absolute contrast at or above the positive floor."""
    return next((n for n, value in enumerate(words, 1)
                 if value and abs(value) >= threshold), None)


def gram_verdict(ranges):
    """Exact Euclidean embeddability of the four face labels with the supplied ranges."""
    if None in ranges:
        return "missed"
    a, b, c, ab, ac, bc = ranges
    x, y, z = 2*a*a, 2*b*b, 2*c*c
    xy, xz, yz = a*a + b*b - ab*ab, a*a + c*c - ac*ac, b*b + c*c - bc*bc
    determinant = x*y*z + 2*xy*xz*yz - x*yz**2 - y*xz**2 - z*xy**2
    minors = (x*y - xy**2, x*z - xz**2, y*z - yz**2, determinant)
    return "incompatible" if min(minors) < 0 else "compatible"


def completion_verdict(ranges, horizon):
    """Test complete delays exactly and incomplete delays against triangle upper bounds.

    An undetected baseline has delay strictly above the last observed update
    in any finite completion. Passing the partial triangle test leaves the
    four-point Euclidean completion undecided.
    """
    exact = gram_verdict(ranges)
    if exact != "missed":
        return exact
    delays = dict(zip(PAIRS, ranges, strict=True))
    for a, b, c in combinations(range(4), 3):
        sides = (delays[a, b], delays[a, c], delays[b, c])
        for i, opposite in enumerate(sides):
            left, right = sides[(i + 1) % 3], sides[(i + 2) % 3]
            if left is None or right is None:
                continue
            upper_bound = left + right
            if (opposite is None and upper_bound <= horizon) or (opposite is not None and opposite > upper_bound):
                return "incompatible"
    return "undecided"


def collinear_holdout(first_five):
    """Predict BC squared when the first five ranges force B and C onto the OA line."""
    a, b, c, ab, ac = first_five
    require(a > 0, "A positive OA baseline must define the comparison axis")
    xb = Fraction(a*a + b*b - ab*ab, 2*a)
    xc = Fraction(a*a + c*c - ac*ac, 2*a)
    require(xb**2 == b*b and xc**2 == c*c, "The five ranges do not place both leaves on the axis")
    return (xb - xc)**2


def euclidean_resolution(ranges):
    """Sharp common absolute error on three equal spokes and three equal leaf separations.

    For vectors v_i from O, sum_{i<j}|v_i-v_j|^2 =
    3 sum_i |v_i|^2 - |sum_i v_i|^2. A fit within eps therefore needs
    (separation - eps)^2 <= 3 (spoke + eps)^2 when eps <= separation.
    A centered equilateral triangle attains equality in both inequalities.
    """
    a, b, c, ab, ac, bc = ranges
    require(a == b == c and ab == ac == bc and ab > sqrt(3)*a,
            "The sharp excess bound requires three equal spokes and excessively separated leaves")
    radius = simplify((a + ab) / (1 + sqrt(3)))
    error = simplify(radius - a)
    vertices = ((0, 0), (radius, 0), (-radius/2, sqrt(3)*radius/2), (-radius/2, -sqrt(3)*radius/2))
    for (i, j), measurement in zip(PAIRS, ranges, strict=True):
        length_squared = sum((x - y)**2 for x, y in zip(vertices[i], vertices[j], strict=True))
        target = measurement + error if i == 0 else measurement - error
        require(simplify(length_squared - target**2) == 0, "Euclidean error bound is unattained")
    return {"minimum_common_absolute_error": str(error), "attaining_center_to_leaf": str(radius),
            "attaining_leaf_to_leaf": str(simplify(ab - error)), "units": "field updates"}


def charge_launches(camera, edges, faces, face_ids, orientation=1):
    """Transport the same heralded charge to each loop, close it, and retrace the approach."""
    require(orientation in (-1, 1), "A signed loop needs one of its two orientations")
    birth, = [g for g in camera["gateways"] if tuple(g[:2]) == SOURCE and g[2] == 49]
    home, donor, _, first, second, outward = birth
    require((first & 3, second & 3, outward) == (0, 2, -3), "Different occupied source or herald")
    graph = nx.Graph()
    graph.add_edges_from(edges)
    tree = nx.bfs_tree(graph, home, sort_neighbors=sorted)
    paths = nx.single_source_shortest_path(tree, home)
    approaches = {i: min((paths[p] for p in faces[i]), key=lambda route: (len(route), route[-1]))
                  for i in face_ids}
    occupied = {donor, home}
    for i, route in approaches.items():
        occupied.update(faces[i])
        occupied.update(route)
    references = sorted(set(paths) - occupied, key=lambda p: (len(paths[p]), p))[:3]
    require(len(references) == 3, "Missing three colour references off every route")
    stocks = dict.fromkeys(graph, WEAK_UP)
    stocks[home], stocks[donor] = VACANT, DOUBLE
    # Three compensators send one positive third each along an enrolled path to
    # the double. Reuse the same balanced preparation on every sender's arm.
    initial = Counter()
    for colour, ref in enumerate(references, 1):
        stocks[ref] = colour
        route = [*reversed(paths[ref]), donor]
        for p, q in zip(route, route[1:]):
            initial[min(p, q), max(p, q)] += 1 if p < q else -1
    field = ElectricField(edges, initial, faces=faces)
    require(field.divergence() == {p: CHARGE_THIRDS[s] for p, s in stocks.items()},
            "Unbalanced source preparation")
    terms = [t for t in repair_terms(VACANT, DOUBLE, field.read(home, donor))
             if t.flux - t.prior_flux == outward]
    require(len({t.collar for t in terms}) == 2 and sum(t.amplitude**2 for t in terms) == Fraction(1, 2)
            and {(t.left, t.right) for t in terms} == {(WEAK_DOWN, WEAK_UP)},
            "Wrong charged branch or collar weight")
    field.apply_term(home, donor, terms[0])
    stocks[home], stocks[donor] = terms[0].left, terms[0].right
    arms = {}
    for i, route in approaches.items():
        start = faces[i].index(route[-1])
        ring = list(faces[i][start:] + faces[i][:start])
        if orientation == -1:
            ring = [ring[0], *reversed(ring[1:])]
        tour = route + ring[1:] + [ring[0]] + list(reversed(route[:-1]))
        moved, launched = stocks.copy(), deepcopy(field)
        for p, q in zip(tour, tour[1:]):
            step = swap_term(moved[p], moved[q], launched.read(p, q))
            launched.apply_term(p, q, step)
            moved[p], moved[q] = step.left, step.right
        require(moved == stocks and launched.divergence() == field.divergence(), "Sender changed the final charge")
        oriented = {(p, q) for p, q in zip(ring, ring[1:] + ring[:1], strict=True)}
        require(all(launched.read(p, q) - field.read(p, q) == 3 * (((p, q) in oriented) - ((q, p) in oriented))
                    for p, q in edges), "Remote operations left a signal on the approach")
        arms[i] = launched
    return references, approaches, field, arms


def experiment():
    camera, edges, faces, origin = load_chart()
    component, gram, tripods = face_tripods(faces, origin)
    face_index = {face: i for i, face in enumerate(component)}
    words = magnetic_words(gram)
    examples = (tripods[0], min(t for t in tripods if t[0] == tripods[-1][0]))
    senders = sorted({i for _, *nodes in tripods for i in nodes})
    references, paths, parked, fields = charge_launches(camera, edges, faces, senders)
    native = {(i, j): [] for _, *nodes in tripods for i in nodes for j in nodes if i != j}
    rim = {j: sides(faces[j]) for j in senders}
    accumulated = dict.fromkeys(native, Fraction(0))
    for tick in range(WAITS + 1):
        for (i, j), trace in native.items():
            value = accumulated[i, j]
            require(value == fields[i]._magnetic[faces[j]] - parked._magnetic[faces[j]],
                    "The receiving observers' six integrated seam readings differ from the magnetic contrast")
            if tick:
                expected = Fraction(int(words[tick - 1][face_index[j], face_index[i]]), 9**(tick - 1))
                require(value == expected, "Native charged circuit disagrees with reciprocal magnetic arrival")
                trace.append(value)
            else:
                require(value == 0, "A receiving face fired before field release")
        if tick < WAITS:
            for i, j in native:
                accumulated[i, j] -= STEP * sum(fields[i].read(p, q) - parked.read(p, q) for p, q in rim[j])
            parked.step()
            for field in fields.values():
                field.step()

    counts = {str(t): Counter() for t in THRESHOLDS}
    completions = {str(t): Counter() for t in THRESHOLDS}
    holdout = Counter()
    ideal_spectra = Counter()
    records = []
    for distance, *nodes in tripods:
        measurements = []
        for a, b in PAIRS:
            p, q = nodes[a], nodes[b]
            series = native[p, q]
            require(series == native[q, p], "Reversed senders disagree on their signed magnetic records")
            measurements.append([arrival(series, t) for t in THRESHOLDS])
        ranges = list(zip(*measurements, strict=True))
        for t, values in zip(THRESHOLDS, ranges, strict=True):
            counts[str(t)][gram_verdict(values)] += 1
            completions[str(t)][completion_verdict(values, WAITS)] += 1
        ideal = ranges[0]
        ideal_spectra[ideal] += 1
        predicted = collinear_holdout(ideal[:5])
        holdout[str(predicted), ideal[5]**2] += 1
        records.append({"center_depth": distance, "faces": nodes, "first_ticks_by_floor": ranges})
    # The full receipt hashes sorted [sender, receiver, eight rational strings]
    # triples as compact UTF-8 JSON. Keep the two endpoint examples in full.
    histories = [[i, j, list(map(str, series))] for (i, j), series in sorted(native.items())]
    history_digest = sha256(json.dumps(histories, separators=(",", ":")).encode("utf-8")).hexdigest()
    example_senders = {i for _, *nodes in examples for i in nodes}
    example_pairs = {(i, j) for _, *nodes in examples for i in nodes for j in nodes if i != j}
    return {"camera_sha256": APERTURE_SHA256, "source_face": origin, "component_faces": len(component),
            "free_ticks": WAITS, "absolute_magnetic_floors": list(map(str, THRESHOLDS)),
            "magnetic_unit": "sharp magnetic word with electric launch in thirds of e",
            "baseline_order": ["OA", "OB", "OC", "AB", "AC", "BC"],
            "tripods": records, "euclidean_gram_counts": counts,
            "euclidean_completion_counts": completions,
            "ideal_six_range_error": [{"ordered_ranges": list(r), "tripods": n, **euclidean_resolution(r)}
                                      for r, n in sorted(ideal_spectra.items())],
            "ideal_BC_holdout": [{"predicted_squared": pred, "measured_squared": actual, "tripods": number}
                                 for (pred, actual), number in sorted(holdout.items())],
            "native_bookings": {"birth": list(SOURCE), "positive_third_references": references,
                                "distinct_senders": len(senders), "directed_histories": len(histories),
                                "all_directed_histories_sha256": history_digest,
                                "example_tripods": [nodes for _, *nodes in examples],
                                "approach_by_face": {str(i): paths[i] for i in sorted(example_senders)},
                                "parked_subtracted_magnetic_words": [
                                    {"sender": i, "receiver": j, "free_ticks_1_to_8": series}
                                    for i, j, series in histories if (i, j) in example_pairs]}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = experiment()
    if args.verify:
        require(matches(OUT, record), "Different reciprocal pulse ranges")
        print("Verified the face tripods, both directed native arrivals and finite-resolution misses.")
    else:
        print(json.dumps(record, indent=2))
