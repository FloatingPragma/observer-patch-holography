"""Compare the magnetic return classification with exact native field evolution."""

from collections import defaultdict
from itertools import combinations
import json
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import SHARP_STOCKS, ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_domain import HERE, chart, magnetic_class
from model.experiments.joined_seam.replay import VACANT, WEAK_DOWN, WEAK_UP


def rim_edges(face):
    return tuple(zip(face, face[1:] + face[:1], strict=True))


def camera_hexagons(edges):
    """Meet two three-edge paths at their opposite corners, with disjoint interiors."""
    neighbors = defaultdict(set)
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    faces = set()
    for start in neighbors:
        paths = defaultdict(list)
        for u in neighbors[start]:
            for v in neighbors[u] - {start}:
                for end in neighbors[v] - {start, u}:
                    if start < end:
                        paths[end].append((u, v))
        for end, ways in paths.items():
            for (p, q), (r, s) in combinations(ways, 2):
                if {p, q}.isdisjoint((r, s)):
                    cycle = (start, p, q, end, s, r)
                    if start == min(cycle):
                        faces.add(min(cycle, (start, r, s, end, q, p)))
    return sorted(faces)


def source_words(edges, faces, gateway, donor=None, receiver=None):
    """Acquire each native birth limb and optional handoff from the same zero reference."""
    a, b, _, first, second, _ = gateway
    fields = {}
    for term in repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3]):
        if term.left in fields:
            continue
        field = ElectricField(edges, faces=faces)
        field.apply_term(a, b, term)
        if donor is not None:
            stock = term.left if donor == a else term.right
            delivery = swap_term(stock, VACANT, field.read(donor, receiver))
            field.apply_term(donor, receiver, delivery)
        fields[term.left] = field
    return fields[WEAK_UP], fields[WEAK_DOWN]


def native_magnetic_class(first, second, faces):
    magnetic = []
    for _ in range(2):
        first.step()
        second.step()
        magnetic.append(tuple(first._magnetic[f] - second._magnetic[f] for f in faces))
    # The native recurrence gives b2 = (2I - K/9)b1. A nonzero b1 equals b2
    # exactly on the exceptional K=9 eigenspace.
    if not any(magnetic[0]):
        return "static"
    if magnetic[0] == magnetic[1]:
        return "three_tick_return"
    return "magnetically_distinct_at_every_positive_tick"


class MagneticReturnTest(unittest.TestCase):
    def test_nine_edge_mode_returns_magnetic_and_electric_words_at_different_ticks(self):
        face = tuple(range(9))
        edges = rim_edges(face)
        field = ElectricField(edges, {edges[0]: 3}, faces=[face])
        initial = [field.read(*edge) for edge in edges]
        self.assertEqual(magnetic_class(np.array([[9]]), np.array([3])), "three_tick_return")
        for tick in range(1, 13):
            field.step()
            self.assertEqual(field._magnetic[face] == 0, tick % 3 == 0)
            self.assertEqual([field.read(*edge) for edge in edges] == initial, tick % 6 in (0, 5))
            if tick % 3 == 0:
                self.assertEqual([field.read(*edge) for edge in edges] == initial, tick % 6 == 0)

    def test_zero_and_mixed_curl_controls(self):
        nine, six = tuple(range(9)), tuple(range(9, 15))
        edges = rim_edges(nine) + rim_edges(six)
        gradient = {edges[0]: 3, edges[1]: -3}
        quiet = ElectricField(edges, gradient, faces=[nine, six])
        excited = ElectricField(edges, {edges[0]: 3, edges[9]: 3}, faces=[nine, six])
        gram = np.diag([9, 6])
        self.assertEqual(magnetic_class(gram, np.zeros(2, dtype=int)), "static")
        self.assertEqual(magnetic_class(gram, np.array([3, 3])), "magnetically_distinct_at_every_positive_tick")
        opening = [quiet.read(*edge) for edge in edges]
        for tick in range(1, 13):
            quiet.step()
            excited.step()
            self.assertEqual(list(quiet._magnetic.values()), [0, 0])
            self.assertEqual([quiet.read(*edge) for edge in edges], opening)
            self.assertEqual(excited._magnetic[nine] == 0, tick % 3 == 0)
            self.assertNotEqual(excited._magnetic[six], 0)

    def test_every_camera_birth_and_booked_current_against_native_steps(self):
        records = json.loads((HERE / "phase-aperture.json").read_bytes())
        for radius in (8, 24):
            sites = {site for site, ring in records["sites"] if ring <= radius}
            gateways = {(a, b): (a, b, rank, first, second, outward)
                        for a, b, rank, first, second, outward in records["gateways"]
                        if a in sites and b in sites and rank is not None}
            edges = list(gateways)
            faces = camera_hexagons(edges)
            neighbors = defaultdict(set)
            for a, b in edges:
                neighbors[a].add(b)
                neighbors[b].add(a)
            panel = chart(records, radius)
            self.assertEqual(len(faces), panel["hexagons"])
            predicted = {}
            for birth in panel["births"]:
                source = tuple(birth["source"])
                predicted[source, None, None] = birth["ordinary"]
                for donor, receiver, label in birth["booked"]:
                    predicted[source, donor, receiver] = label

            measured = {}
            for source, gateway in gateways.items():
                if gateway[3] >> 4 != 1:
                    continue
                routes = [(None, None)] + [(donor, receiver) for donor in source
                                           for receiver in sorted(neighbors[donor].difference(source))]
                for donor, receiver in routes:
                    first, second = source_words(edges, faces, gateway, donor, receiver)
                    measured[source, donor, receiver] = native_magnetic_class(first, second, faces)
            self.assertDictEqual(measured, predicted)
