import json
from itertools import combinations
import unittest

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_08 import radiative_readout as experiment


class ContactRadiation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chart = experiment.load_chart()
        cls.edges, _, _, cls.divergence, cls.boundary = experiment.geometry(
            json.loads(experiment.WIRING.read_bytes())
        )
        cls.index = cls.edges.index(experiment.PROBE)
        cls.meter = experiment.FarMeter(cls.boundary, cls.index)
        cls.data = experiment.report()

    def test_vertex_potential_drop_and_independent_magnetic_receiver(self):
        source_index = self.edges.index(self.chart.source)
        reduced = self.divergence[:-1, :]
        injection = reduced[:, source_index]
        potential = (reduced * reduced.T).inv() * injection
        self.assertEqual(potential.dot(injection), sp.Rational(self.data["effective_resistance"]))

        measured = list(map(sp.Rational, self.data["clear_minus_held_far_flux_e"]))
        other = json.loads((experiment.WIRING.parent / "collective-response.json").read_bytes())
        for before, after, row in zip(measured[:-1], measured[1:], other["far_field_records"][1:7], strict=True):
            magnetic = sp.Matrix(list(map(sp.Rational, row["three_face_magnetic_readings_thirds"]))) / 3
            self.assertEqual(after - before, experiment.H * self.boundary[self.index, :].dot(magnetic))
        self.assertEqual(measured[:4], [0, 0, 0, sp.Rational(1, 729)])

    def test_far_energy_for_arbitrary_mixed_packet_and_static_offset(self):
        # Polarization on the six coordinates checks every coefficient of a
        # quadratic energy, including the staggered electric–magnetic cross terms.
        directions = [sp.eye(6)[:, i] for i in range(6)]
        for packet in directions + [a + b for a, b in combinations(directions, 2)]:
            e = self.boundary * packet[:3, :]
            b = packet[3:, :]
            initial_energy = experiment.optics(e, b, self.boundary)
            samples = []
            for _ in range(7):
                samples.append(e[self.index] - sp.Rational(5, 7))
                b = b - experiment.H * self.boundary.T * e
                e = e + experiment.H * self.boundary * b
            self.assertEqual(self.meter.energy(samples), initial_energy)
            low, high = self.meter.rounded_interval(samples)
            self.assertLessEqual(low, initial_energy)
            self.assertGreaterEqual(high, initial_energy)

        # Six raw reads admit a positive-energy packet with a constant trace.
        six = self.meter.observation[:6, :]
        invisible, = (six[1:, :] - six[:-1, :]).nullspace()
        self.assertGreater(invisible.dot(self.meter.metric * invisible), 0)
        self.assertEqual(len(set(six * invisible)), 1)

    def test_equal_input_energies_allow_dark_and_bright_restoration(self):
        dark, quiet_input, bright = self.data["trials"]
        self.assertEqual(dark["initial_total_field_energy"], bright["initial_total_field_energy"])
        for trial, expected in zip((dark, quiet_input, bright), ("0", "35/408", "35/102"), strict=True):
            clear = trial["outcomes"]["cleared"]
            self.assertEqual(clear["probability_per_strict_input"], "1/2")
            self.assertEqual(clear["measurement"]["post_material_on_source"], [5, 4])
            self.assertEqual(clear["measurement"]["far_energy"], expected)
        self.assertEqual(quiet_input["outcomes"]["cleared"]["change_in_total_field_energy"], "25/102")
        self.assertEqual(quiet_input["outcomes"]["retained"]["measurement"]["far_energy"], "0")
