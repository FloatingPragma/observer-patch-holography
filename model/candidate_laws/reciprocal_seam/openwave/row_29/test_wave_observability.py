"""Check which signed electric receivers distinguish free face fields."""

from fractions import Fraction
import unittest

import numpy as np
from sympy import Matrix, Rational, eye, zeros

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_29 import wave_observability as study


class WaveObservabilityTest(unittest.TestCase):
    def test_small_observer_against_rational_state_transfer(self):
        gram = np.array([[4, -1, 0], [-1, 4, -1], [0, -1, 4]])
        # The middle receiver misses the odd mode, an end receiver also sees it.
        for sensor, upper in [(1, 2), (0, 3)]:
            bounds = study.certify_array(gram, [sensor], upper)
            transfer = zeros(3).row_join(eye(3)).col_join(
                (-eye(3)).row_join(2 * eye(3) - Rational(1, 9) * Matrix(gram)))
            observed = zeros(0, 6)
            row = eye(6)[3 + sensor, :]
            for _ in range(6):
                observed = observed.col_join(row)
                row = row * transfer
            for name, matrix in [("arbitrary_free_phase", observed),
                                 ("zero_initial_magnetic", observed[:, 3:])]:
                receipt = bounds[name]
                self.assertEqual(matrix.rank(), receipt["rank"])
                self.assertEqual(matrix[:receipt["sufficient_steps"], :].rank(), matrix.rank())

    def test_reference_windows_against_rational_electric_and_magnetic_evolution(self):
        gram = np.array([[4, -1, 0], [-1, 4, -1], [0, -1, 4]])
        h, k = Rational(1, 3), Matrix(gram)
        transfer = (eye(3) - h**2 * k).row_join(h * eye(3)).col_join((-h * k).row_join(eye(3)))
        # This instrument reads the electric word directly, including at the launch.
        for sensors in ([0], [0, 2]):
            first = study.reference_windows(gram, sensors)
            rows = eye(6)[sensors, :]
            observed = zeros(0, 6)
            for _ in range(6):
                observed = observed.col_join(rows)
                rows = rows * transfer
            for name, matrix in (("zero_initial_magnetic", observed[:, :3]), ("arbitrary_free_phase", observed)):
                tick = first[name]
                self.assertLess(matrix[:tick * len(sensors), :].rank(), matrix.cols)
                self.assertEqual(matrix[:(tick + 1) * len(sensors), :].rank(), matrix.cols)

    def test_sharp_blind_fields_on_native_signed_seams(self):
        _, edges, faces, source = study.load_chart()
        ids, gram = study.component_gram(faces, source)
        incidence = study.signed_incidence(faces)
        modes = study.compact_modes(gram, ids, incidence)
        receivers = [study.private_seam(faces, i) for i in study.RECEIVERS]
        for mode in modes:
            amplitude = dict(mode["face_amplitudes"])
            initial = {edge: sum(sign * amplitude.get(i, 0) for i, sign in columns)
                       for edge, columns in incidence.items()}
            field = ElectricField(edges, initial, faces=faces)
            self.assertFalse(any(field.divergence().values()))
            electric, magnetic = Fraction(1), Fraction(0)
            for _ in range(4):
                previous = [field.read(*seam) for seam in receivers]
                field.step(study.STEP)
                magnetic -= study.STEP * mode["eigenvalue"] * electric
                electric += study.STEP * magnetic
                for old, seam, i in zip(previous, receivers, study.RECEIVERS, strict=True):
                    self.assertEqual((field.read(*seam) - old) / study.STEP,
                                     magnetic * amplitude.get(i, 0))
                # Test the entire instrument domain. No unselected seam can see
                # this preparation if its signed initial amplitude is zero.
                self.assertTrue(all(field.read(*seam) == electric * initial.get(seam, 0) for seam in edges))

    def test_bounded_decoder_lifts_signs_and_rejects_an_aliased_reading(self):
        gram = np.array([[4, -1, 0], [-1, 4, -1], [0, -1, 4]])
        weights = [-(study.PRIME // 2), 0, study.PRIME // 2]
        # Independent exact second-order evolution of an initial electric loop mixture.
        k = Matrix(gram)
        previous, current = zeros(3, 1), -k * Matrix(weights)
        samples = []
        for tick in range(1, 5):
            samples.append([int(current[0] * 9**(tick - 1))])
            previous, current = current, (2 * eye(3) - k / 9) * current - previous
        self.assertEqual(study.decode_weights(gram, [0], samples), weights)
        initial = [3 * weights[0]]
        self.assertEqual(study.decode_weights(gram, [0], samples[:2], initial), weights)
        with self.assertRaisesRegex(ValueError, "initial seam"):
            study.decode_weights(gram, [0], samples[:2], [initial[0] + study.PRIME])
        with self.assertRaisesRegex(ValueError, "Too few"):
            study.decode_weights(gram, [0], samples[:2])
        for offset in (1, study.PRIME):
            corrupt = [list(r) for r in samples]
            corrupt[-1][0] += offset
            with self.assertRaises(ValueError):
                study.decode_weights(gram, [0], corrupt)

    def test_registered_upper_and_lower_bounds_agree(self):
        evidence = study.result()
        self.assertEqual(len(evidence["component_faces"]), 103)
        self.assertEqual(evidence["named_launch_spatial_orbit_rank"], 100)
        decode = evidence["sharp_field_decoding"]
        self.assertEqual(decode["recovered_weights_in_component_order"][:3], [-5003, 0, 5003])
        self.assertEqual(len(decode["training_readings"]), 35)
        t0 = decode["initial_seam_comparison"]
        self.assertEqual(t0["known_reference_decoding_updates"], 34)
        self.assertEqual(t0["stationary_offset_rank"], 3)
        self.assertEqual(t0["parked"], [3, -6, 9])
        indices = [evidence["component_faces"].index(i) for i in study.RECEIVERS]
        self.assertEqual([a - b for a, b in zip(t0["launched"], t0["parked"], strict=True)],
                         [3 * decode["recovered_weights_in_component_order"][i] for i in indices])
        self.assertEqual(evidence["known_reference_updates_with_launch_read"],
                         {"zero_initial_magnetic": 34, "arbitrary_free_phase": 69})
        shorter = evidence["known_reference_shorter_windows"]
        self.assertEqual(shorter["zero_initial_magnetic"], {
            "updates": 33, "scalar_readings_including_launch": 102, "unknowns": 103})
        self.assertEqual(shorter["arbitrary_free_phase"], {
            "updates": 68, "zero_midpoint_step": 34, "earlier_scalar_readings": 102,
            "unknowns_at_preceding_step": 103})
        self.assertEqual(decode["held_seams"], 440)
        self.assertEqual([(r["step"], r["nonzero"]) for r in decode["held"]], [(s, 440) for s in range(36, 41)])
        for key, values in [
            ("zero_initial_magnetic", [(100, 100), (101, 101), (102, 51), (103, 35)]),
            ("arbitrary_free_phase", [(200, 200), (202, 202), (204, 102), (206, 70)]),
        ]:
            self.assertEqual([(a[key]["rank"], a[key]["sufficient_steps"]) for a in evidence["arrays"]],
                             values)
        self.assertEqual([a["blind_eigenvalues"] for a in evidence["arrays"]],
                         [[6, 7, 8], [7, 8], [8], []])
