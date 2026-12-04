"""Independent current, field and graph controls for the five contact panels."""

from fractions import Fraction
import json
import unittest

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_domain import enrolled_hexagons
from model.candidate_laws.reciprocal_seam.openwave.row_08 import contact_survey as survey


class ContactSurvey(unittest.TestCase):
    def test_settled_receivers_and_retained_zero_current(self):
        # The pointer alone forecasts the two independent settled stock charges.
        donorside = [10, 0, 18, 5, 2, 1, -3, 0, 3]
        vacancy = [11, 2, 24, 5, 0, 1, 0, -3, -3]
        self.assertTrue(survey.contact_outcome([donorside, vacancy]))
        with self.assertRaises(ValueError):
            survey.contact_outcome([donorside, vacancy[:-2] + [0, -3]])
        donorside[-2:] = [-3, 0]
        vacancy[-2:] = [0, 0]
        self.assertFalse(survey.contact_outcome([donorside, vacancy]))

    def test_dark_harmonic_loop_and_tree_have_different_restored_fields(self):
        # One measured hexagon, a four-link unmeasured loop with a common vertex,
        # and a leaf. Inject a unit current in each of the three regions in turn.
        ring = list(range(6))
        edges = [(i, i + 1) for i in range(5)] + [(0, 5), (5, 6), (6, 7), (7, 8), (5, 8), (8, 9)]
        faces, curl = survey.active_faces(edges)
        self.assertEqual(faces, [tuple(ring)])
        divergence, components = survey.grounded_divergence(range(10), edges)
        self.assertEqual(components, 1)
        slots = [edges.index(x) for x in [(0, 1), (6, 7), (8, 9)]]
        currents = sp.eye(len(edges))[:, slots]
        radiative = survey.projected_energies(curl * curl.T, curl * currents)
        electrostatic = survey.projected_energies(divergence * divergence.T, divergence * currents)
        self.assertEqual(radiative, [Fraction(1, 12), 0, 0])
        self.assertEqual(electrostatic, [Fraction(5, 12), Fraction(3, 8), Fraction(1, 2)])

    def test_farthest_face_at_the_last_first_arrival(self):
        chart, _ = survey.aperture_contacts()
        edges = [(a, b) for a, b, rank, *_ in chart["gateways"] if rank is not None]
        neighbors = {a: set() for a, _ in chart["sites"]}
        for a, b in edges:
            neighbors[a].add(b)
            neighbors[b].add(a)
        faces = enrolled_hexagons(neighbors)
        # Compare the direct native kick with the first-hit polynomial, even at
        # the small signal on the most delayed geometrically nominated receiver.
        receipts = json.loads((survey.HERE / "contact-survey.json").read_bytes())["camera"]["contacts"]
        eligible = [r for r in receipts if r["geometric_receiver"] and r["geometric_receiver"]["first_tick"]]
        source = max(eligible, key=lambda r: r["geometric_receiver"]["first_tick"])
        a, b = source["edge"]
        gate, = (g for g in chart["gateways"] if (g[0], g[1]) == (a, b))
        incoming = (6, 0) if gate[3] & 3 == 2 else (0, 6)
        strict = next(t for t in repair_terms(*incoming) if t.flux)
        meter = ElectricField(edges, faces=faces)
        # The matched stationary gradient cancels exactly in the field difference.
        meter.apply_term(a, b, strict)
        probe = source["geometric_receiver"]
        face = tuple(probe["face"])
        for tick in range(1, survey.FIELD_TICKS + 1):
            meter.step()
            reading = meter._magnetic[face] / 3  # native pointers are in thirds of e
            if tick <= probe["first_tick"]:
                self.assertEqual(reading, Fraction(probe["first_magnetic_e"]) if tick == probe["first_tick"] else 0)
            self.assertEqual(round(reading / survey.MAGNETIC_BIN), probe["signed_magnetic_bins"][tick])

    def test_booked_single_pair_can_copy_the_entire_field_signal(self):
        # Both mechanisms change (-e,0) to (0,-e). Their source loads and
        # collar differ; all later field-only instruments receive identical input.
        for incoming in (0, Fraction(2, 7), -3):
            clearing = [t for t in repair_terms(6, 0, incoming) if (t.left, t.right) == (4, 5)]
            booking = swap_term(5, 4, incoming)
            for term in clearing:
                self.assertEqual((term.left, term.right, term.flux), (booking.left, booking.right, booking.flux))
                self.assertIsNotNone(term.collar)
            self.assertIsNone(booking.collar)
