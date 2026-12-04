"""Independent current, field and graph controls for the five contact panels."""

from collections import Counter
from fractions import Fraction
import json
import unittest

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_domain import enrolled_hexagons
from model.candidate_laws.reciprocal_seam.openwave.row_08 import contact_survey as survey


class ContactSurvey(unittest.TestCase):
    def test_settled_receivers_and_retained_zero_current(self):
        # Check both owners' stored charges against their common current record.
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

    def test_native_field_arrivals_and_receiver_traces_for_all_camera_contacts(self):
        chart, _ = survey.aperture_contacts()
        gates = {(a, b): left for a, b, rank, left, *_ in chart["gateways"] if rank is not None}
        neighbors = {a: set() for a, _ in chart["sites"]}
        for a, b in gates:
            neighbors[a].add(b)
            neighbors[b].add(a)
        faces = enrolled_hexagons(neighbors)
        receipts = json.loads((survey.HERE / "contact-survey.json").read_bytes())["camera"]["contacts"]
        for source in receipts:
            a, b = source["edge"]
            with self.subTest(edge=(a, b)):
                incoming = (6, 0) if gates[a, b] & 3 == 2 else (0, 6)
                strict = next(t for t in repair_terms(*incoming) if t.flux)
                meter = ElectricField(gates, faces=faces)
                # The stationary gradient has zero curl throughout both free evolutions.
                meter.apply_term(a, b, strict)
                probe = source["geometric_receiver"]
                receiver = tuple(probe["face"]) if probe else None
                first = {}
                bins = []
                for tick in range(survey.FIELD_TICKS + 1):
                    if tick:
                        meter.step()
                    for face, value in meter._magnetic.items():
                        if value and face not in first:
                            first[face] = (tick, Fraction(value, 3))
                    if probe:
                        bins.append(round(meter._magnetic[receiver] / (3 * survey.MAGNETIC_BIN)))
                if probe:
                    self.assertEqual(bins, probe["signed_magnetic_bins"])
                    self.assertEqual(first.get(receiver, (None, 0)),
                                     (probe["first_tick"], Fraction(probe["first_magnetic_e"])))
                counts = Counter(str(tick) for tick, _ in first.values())
                self.assertEqual(counts, source["visible_faces_by_first_tick"])
                self.assertEqual(len(faces) - len(first), source["faces_dark_at_every_tick"])
                self.assertEqual(sum(a not in f and b not in f for f in first), source["remote_faces_with_signal"])

    def test_receiver_subtracts_the_common_field_before_rounding(self):
        face = tuple(range(6))
        seams = list(zip(face, face[1:] + face[:1], strict=True))
        # A divergence-free circulation gives the reference a quarter-bin signal.
        background = dict.fromkeys(seams, 3 * survey.MAGNETIC_BIN / 8)
        reference = ElectricField(seams, initial=background, faces=[face])
        clearing = ElectricField(seams, initial=background, faces=[face])
        term = next(t for t in repair_terms(6, 0, clearing.read(0, 1)) if (t.left, t.right) == (4, 5))
        clearing.apply_term(0, 1, term)
        reference.step()
        clearing.step()
        bin_thirds = 3 * survey.MAGNETIC_BIN
        reference_bins = reference._magnetic[face] / bin_thirds
        clearing_bins = clearing._magnetic[face] / bin_thirds
        predicted = survey.binned_series([{0: 6}], {0: 1}, 0)[1]
        self.assertEqual(reference_bins, Fraction(-1, 4))
        self.assertEqual(round(clearing_bins - reference_bins), predicted)
        self.assertNotEqual(round(clearing_bins) - round(reference_bins), predicted)

    def test_reflection_cancels_the_signal_at_a_reachable_remote_face(self):
        # Two faces share the source seam (0,1). A third meets both and a fourth
        # meets only the third. The opposite circulations cancel at that junction.
        loops = [(0, 1, 2, 3, 4, 5), (1, 0, 6, 7, 8, 9),
                 (6, 0, 5, 10, 11, 12), (11, 10, 13, 14, 15, 16)]
        edges = sorted({tuple(sorted(edge)) for face in loops
                        for edge in zip(face, face[1:] + face[:1], strict=True)})
        faces, curl = survey.active_faces(edges)
        gram = curl * curl.T
        source = (0, 1)
        impulse = curl[:, edges.index(source)]
        self.assertEqual(gram * impulse, 7 * impulse)
        couplings = [{} for _ in faces]
        for i, j, entry in gram.row_list():
            couplings[i][j] = int(entry)
        incident = {i: int(v) for i, v in enumerate(impulse) if v}
        result = survey.reading_series(couplings, incident, faces, source)
        self.assertEqual(result["reachable_by_adjacency_but_dark"], 2)
        self.assertEqual(result["remote_faces_with_signal"], 0)
        receiver = result["geometric_receiver"]
        self.assertEqual(set(receiver["face"]), set(loops[3]))
        self.assertEqual(receiver["face_distance"], 2)
        self.assertIsNone(receiver["first_tick"])
        self.assertEqual(receiver["signed_magnetic_bins"], [0] * (survey.FIELD_TICKS + 1))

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
