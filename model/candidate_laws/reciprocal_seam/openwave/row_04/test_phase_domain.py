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

    def test_wide_camera_native_repair_and_booked_currents(self):
        records = json.loads((HERE / "phase-aperture.json").read_bytes())
        panel = chart(records, 24)
        births = {tuple(birth["source"]): birth for birth in panel["births"]}
        gateways = {(a, b): (a, b, rank, first, second, outward)
                    for a, b, rank, first, second, outward in records["gateways"] if rank is not None}
        edges = list(gateways)
        faces = camera_hexagons(edges)
        self.assertEqual(len(faces), panel["hexagons"])
        cases = (
            ((1557803337, 1557806214), None, None, False),
            ((1557804710, 1557804711), None, None, True),
            ((1557804710, 1557804711), 1557804710, 1557804716, True),
            ((1557804710, 1557804711), 1557804711, 1557804708, False),
        )
        for source, donor, receiver, is_static in cases:
            birth = births[source]
            classification = birth["ordinary"] if donor is None else next(
                k for p, q, k in birth["booked"] if (p, q) == (donor, receiver))
            self.assertEqual(classification, "static" if is_static else "magnetically_distinct_at_every_positive_tick")
            first, second = source_words(edges, faces, gateways[source], donor, receiver)
            for _ in range(6):
                first.step()
                second.step()
                self.assertEqual(first._magnetic == second._magnetic, is_static)
