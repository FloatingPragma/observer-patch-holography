from fractions import Fraction
from hashlib import sha256
import json
import unittest

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_04 import catalogue_phase, recovery_meter
from model.candidate_laws.reciprocal_seam.openwave.row_04.catalogue_phase import INPUTS
from model.candidate_laws.reciprocal_seam.openwave.row_04.local_visibility import camera_records
from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_domain import HERE
from model.candidate_laws.reciprocal_seam.openwave.row_04.recovery_aperture import RegisterChart
from model.candidate_laws.reciprocal_seam.openwave.row_04.test_phase_domain import camera_hexagons


class ArchiveFirstDifferences(unittest.TestCase):
    def check_chart(self, camera, specimens):
        edges = [(a, b) for a, b, rank, *_ in camera["gateways"] if rank is not None]
        faces = camera_hexagons(edges)
        for specimen in specimens:
            path = specimen["path"]
            with self.subTest(path=path, radius=camera["radius"]):
                initial = dict.fromkeys(zip(path, path[1:]), 3)
                field = ElectricField(edges, initial, faces=faces)
                links, magnetic = {}, {}
                for tick in range(specimen["last_first_difference"] + 6):
                    for edge in edges:
                        if field.read(*edge):
                            links.setdefault(edge, tick)
                    for face in faces:
                        if field._magnetic[face]:
                            magnetic.setdefault(face, tick)
                    field.step()
                words = [[*key, t] for key, t in sorted(links.items())]
                words.extend([*key, t] for key, t in sorted(magnetic.items()))
                digest = sha256(json.dumps(words, separators=(",", ":")).encode("ascii")).hexdigest()
                self.assertEqual(digest, specimen["registers_and_first_ticks_sha256"])

    def test_native_updates_at_every_archived_detector(self):
        receipt = json.loads((HERE / "recovery-aperture.json").read_bytes())
        for chamber in receipt["chambers"]:
            self.check_chart(camera_records(halo=chamber["radius"] == 26), chamber["births"])
        for item, camera in zip(receipt["catalogue"], json.loads(INPUTS.read_bytes()), strict=True):
            self.check_chart(camera, [item["ordinary"], item["booked"]])


class CatalogueReturn(unittest.TestCase):
    def test_return_preserves_input_and_loses_contrast_with_one_inverse_step_missing(self):
        case, = (c for c in json.loads(INPUTS.read_bytes())
                 if c["run"] == "level202-r7904" and c["tag"] == "upper_z")
        native = catalogue_phase.specimen(case)
        a, b, receiver = native["source_partner_receiver"]
        path = (receiver, a, b)
        circuit = RegisterChart(case)
        _, faces = circuit.first_difference(path)
        limbs = recovery_meter.booked_limbs(case, native, circuit)
        for _ in range(3):
            for limb in limbs:
                limb.field.step()

        def snapshot():
            return [(s.stocks.copy(), recovery_meter.field_word(circuit, s.field), s.amplitude, s.collar)
                    for s in limbs]

        before = snapshot()
        intact, flipped, copied = recovery_meter.phase_controls(limbs)
        for arm, ticks, expected in ((flipped, 3, 0), (copied, 3, Fraction(1, 2)),
                                     (intact, 2, Fraction(1, 2)), (intact, 3, 1)):
            self.assertEqual(recovery_meter.masked_return(circuit, arm, path, faces, ticks), expected)
            self.assertEqual(snapshot(), before)


class RegisterSupport(unittest.TestCase):
    def setUp(self):
        # Two hexagons share a seam. A third arm has a nonzero charge current and zero curl.
        rims = [(0, 1, 2, 3, 4, 5), (0, 1, 6, 7, 8, 9)]
        edges = {tuple(sorted((a, b))) for face in rims for a, b in zip(face, face[1:] + face[:1])}
        edges.update({(9, 10), (10, 11)})
        self.chart = RegisterChart({"sites": [(p, 0) for p in range(12)],
                                    "gateways": [[a, b, 0] for a, b in sorted(edges)]})

    def test_exact_first_ticks_match_native_update(self):
        chart = self.chart
        for path in ((2, 1), (2, 1, 6), (0, 1), (10, 9), (11, 10, 9)):
            with self.subTest(path=path):
                initial = dict.fromkeys(zip(path, path[1:]), 3)
                field = ElectricField(chart.edges, initial, faces=chart.faces)
                links, faces = {}, {}
                for tick in range(9):
                    for edge in chart.edges:
                        if field.read(*edge):
                            links.setdefault(edge, tick)
                    for i, face in enumerate(chart.faces):
                        if field._magnetic[face]:
                            faces.setdefault(i, tick)
                    field.step()
                self.assertEqual((links, faces), chart.first_difference(path))

    def test_symmetric_releases_cancel_on_the_shared_register(self):
        links, faces = self.chart.first_difference((2, 1, 6))
        self.assertEqual(set(faces), {0, 1})
        self.assertNotIn((0, 1), links)
        self.assertNotIn((9, 10), links)

    def test_rejects_missing_and_refused_path(self):
        with self.assertRaises(ValueError):
            self.chart.first_difference((2, 10))
        camera = {"sites": [(0, 0), (1, 1)], "gateways": [[0, 1, None]]}
        with self.assertRaises(ValueError):
            RegisterChart(camera).first_difference((0, 1))
