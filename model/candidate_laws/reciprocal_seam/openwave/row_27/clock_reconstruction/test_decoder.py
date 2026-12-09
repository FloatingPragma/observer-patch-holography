"""Exercise the clock inverse with an independent spectral evolution and readout."""

import cmath
import copy
import json
import math
import random
import unittest
from fractions import Fraction
from unittest.mock import patch

from . import experiment
from .decoder import reconstruct


INITIAL = {"flux": 1, "phase": 0.5}


def spectral_readings(coefficient, exposure, *, gain=1.0, energy_offset=0.0, analyzer=-math.pi/2):
    """Apply the spectral projectors of gain*(E + coefficient*P) + energy_offset*I to w0."""
    h00 = gain*(0.5 + coefficient) + energy_offset
    h11 = gain*0.5 + energy_offset
    h01 = -gain*0.5
    gap = math.hypot(h00-h11, 2*h01)
    low, high = (h00+h11-gap)/2, (h00+h11+gap)/2
    slow, fast = cmath.exp(-1j*low*exposure), cmath.exp(-1j*high*exposure)
    # In the upper spectral projection of w0, the components are (h00-low, h01)/gap.
    word0 = slow + (fast-slow)*(h00-low)/gap
    word1 = (fast-slow)*h01/gap
    return {
        "flux": abs(word0)**2,
        "phase": abs(word0-word1)**2/2,
        "phase_y": abs(cmath.exp(-1j*analyzer)*word0-word1)**2/2,
    }


def covers(arcs, turns):
    turn = turns % 1
    return any(lo <= turn <= hi or (turn == 0 and hi == 1) for lo, hi in arcs)


class ClockInverseTests(unittest.TestCase):
    def test_analyzer_handedness_distinguishes_the_two_visits(self):
        exposures = (math.pi/2, 3*math.pi/2)
        first, later = [spectral_readings(0, t) for t in exposures]
        self.assertAlmostEqual(first["flux"], later["flux"])
        self.assertAlmostEqual(first["phase"], later["phase"])
        self.assertAlmostEqual(first["phase_y"], 0)
        self.assertAlmostEqual(later["phase_y"], 1)
        for observed, true_turn, reflected_turn in ((first, 0.25, 0.75), (later, 0.75, 0.25)):
            arcs = reconstruct(INITIAL, observed, 1e-12)["phase_turns_mod_one"]
            self.assertTrue(covers(arcs, true_turn))
            self.assertFalse(covers(arcs, reflected_turn))
        reversed_analyzer = spectral_readings(0, exposures[0], analyzer=math.pi/2)
        wrong = reconstruct(INITIAL, reversed_analyzer, 1e-12)["phase_turns_mod_one"]
        self.assertTrue(covers(wrong, 0.75))
        self.assertFalse(covers(wrong, 0.25))

    def test_calibrated_axis_and_phase_survive_probability_errors(self):
        rng = random.Random(190027)
        error = 1e-5
        def perturb(values):
            return {k: min(1.0, max(0.0, p+rng.uniform(-error, error))) for k, p in values.items()}

        for _ in range(80):
            coefficient = rng.uniform(-3, 3)
            turns = rng.uniform(0.06, 0.94)
            exposure = math.tau*turns/math.hypot(1, coefficient)
            observed = spectral_readings(coefficient, exposure)
            with self.subTest(coefficient=coefficient, turns=turns):
                result = reconstruct(perturb(INITIAL), perturb(observed), error)
                self.assertEqual(result["status"], "resolved")
                lo, hi = result["coefficient"]
                self.assertLessEqual(lo, coefficient)
                self.assertGreaterEqual(hi, coefficient)
                self.assertTrue(covers(result["phase_turns_mod_one"], turns))

    def test_wraps_overall_rate_and_energy_zero_are_unobservable(self):
        coefficient, exposure = -0.75, 1.23
        gap = math.hypot(1, coefficient)
        first = spectral_readings(coefficient, exposure)
        for repeated in (spectral_readings(coefficient, exposure+7*math.tau/gap),
                         spectral_readings(coefficient, exposure/3, gain=3, energy_offset=0.61)):
            for query in first:
                self.assertAlmostEqual(first[query], repeated[query], places=13)
            result = reconstruct(INITIAL, repeated, 1e-10)
            self.assertTrue(covers(result["phase_turns_mod_one"], exposure*gap/math.tau))
            self.assertLessEqual(result["coefficient"][0], coefficient)
            self.assertGreaterEqual(result["coefficient"][1], coefficient)

    def test_integer_revivals_and_subresolution_displacement(self):
        for coefficient in (-2.5, 0.0, 0.5):
            period = math.tau/math.hypot(1, coefficient)
            for exposure in (0, period, 3*period, period*(1-1e-7)):
                observed = spectral_readings(coefficient, exposure)
                result = reconstruct(INITIAL, observed, 1e-8)
                self.assertEqual(result, {"status": "unresolved flux displacement"})

    def test_sine_sign_inside_allowance_keeps_both_phase_arcs(self):
        result = reconstruct(INITIAL, {"flux": 0, "phase": 0.5, "phase_y": 0.5}, 1e-4)
        arcs = result["phase_turns_mod_one"]
        self.assertTrue(any(lo < 0.5 for lo, _ in arcs))
        self.assertTrue(any(hi > 0.5 for _, hi in arcs))

    def test_rejects_incompatible_preparation_weights_and_mixed_terminal(self):
        terminal = {"flux": 0.5, "phase": 0.5, "phase_y": 0}
        with self.assertRaises(ValueError):
            reconstruct(dict(INITIAL, flux=0.8), terminal, 1e-4)
        with self.assertRaises(ValueError):
            reconstruct(INITIAL, dict(terminal, phase_y=-0.1), 1e-4)
        with self.assertRaises(ValueError):
            reconstruct(INITIAL, dict(terminal, phase_y=0.5), 1e-4)


class ClockExperimentTests(unittest.TestCase):
    def test_complete_replay_matches_stored_reconstruction(self):
        stored = json.loads((experiment.HERE/"reconstruction.json").read_bytes())
        self.assertEqual(experiment.run(), stored)

    def test_held_out_result_cannot_change_its_own_forecast(self):
        observations = json.loads((experiment.HERE/"observations.json").read_bytes())
        settings = json.loads((experiment.HERE/"scoring.json").read_bytes())
        baseline = experiment.score(observations, settings)
        report = baseline["held_out_singlet_forecasts"][0]
        training = baseline["readings"][report["training_id"]]["coefficient"]
        error = Fraction(str(observations["probability_allowance"]))

        def predict(row):
            return experiment.forecast_singlet(training, row["initial"], row["final"]["flux"], error)

        modified = copy.deepcopy(observations)
        target = experiment.indexed(modified["cohorts"])[report["id"]]
        self.assertEqual(predict(target), report["predicted"])
        target["final"]["phase"] = 0 if target["final"]["phase"] > 0.5 else 1
        self.assertEqual(predict(target), report["predicted"])
        # Freeze the per-visit inversions so corruption must be caught by the
        # cross-visit forecast itself, even if all per-visit checks pass.
        with patch.object(experiment, "read_observations", return_value=baseline["readings"]):
            with self.assertRaisesRegex(ValueError, "withheld singlet"):
                experiment.score(modified, settings)

    def test_forecast_runs_with_withheld_columns_removed(self):
        data = json.loads((experiment.HERE/"observations.json").read_bytes())
        key = json.loads((experiment.HERE/"scoring.json").read_bytes())
        expected = experiment.score(data, key)["held_out_singlet_forecasts"]
        rows, visits = experiment.indexed(data["cohorts"]), experiment.indexed(key["cohorts"])
        for name, visit in visits.items():
            del visit["lambda"]
            del rows[name]["final"]["phase_y"]
            if visit["suite"] == "crossed":
                del rows[name]["final"]["phase"]
        forecasts = experiment.forecast_panels(rows, visits, Fraction(str(data["probability_allowance"])))
        self.assertEqual(len(forecasts), 12)
        for record in expected:
            replay = forecasts[record["id"]]
            self.assertEqual((replay["training_id"], replay["predicted"]),
                             (record["training_id"], record["predicted"]))

    def test_forecast_must_cover_both_edges_of_held_query(self):
        data = json.loads((experiment.HERE/"observations.json").read_bytes())
        key = json.loads((experiment.HERE/"scoring.json").read_bytes())
        rows = experiment.indexed(data["cohorts"])
        predictions = experiment.forecast_panels(
            rows, experiment.indexed(key["cohorts"]), Fraction(str(data["probability_allowance"])))
        name = next(iter(predictions))
        # The forecast still contains the measured centre, but excludes its lower error bar.
        predictions[name]["predicted"][0] = rows[name]["final"]["phase"]
        with patch.object(experiment, "forecast_panels", return_value=predictions):
            with self.assertRaisesRegex(ValueError, "withheld singlet"):
                experiment.score(data, key)

    def test_equal_generator_at_other_endpoint_is_not_a_matched_calibration(self):
        data = json.loads((experiment.HERE/"observations.json").read_bytes())
        key = json.loads((experiment.HERE/"scoring.json").read_bytes())
        visits = [r for r in key["cohorts"] if r["suite"] == "crossed" and r["exposure_over_pi"] == [1, 3]]
        first = next(r for r in visits if (r["owner"], r["flux_thirds"]) == (1, 3))
        other = next(r for r in visits if (r["owner"], r["flux_thirds"]) == (66, -3))
        self.assertEqual(first["lambda"], other["lambda"])
        first["preparation"] = other["preparation"]
        with self.assertRaisesRegex(ValueError, "preparation label"):
            experiment.score(data, key)

    def test_zero_exposure_checks_each_query_even_when_the_inverse_is_unresolved(self):
        data = json.loads((experiment.HERE/"observations.json").read_bytes())
        key = json.loads((experiment.HERE/"scoring.json").read_bytes())
        zero = next(s for s in key["cohorts"] if s["exposure_over_pi"][0] == 0)
        target = experiment.indexed(data["cohorts"])[zero["id"]]
        for field in ("phase", "phase_y"):
            with self.subTest(field=field):
                original = target["final"].copy()
                target["final"].update(flux=0.9999)
                target["final"][field] = 0.51
                self.assertEqual(reconstruct(target["initial"], target["final"], data["probability_allowance"]),
                                 {"status": "unresolved flux displacement"})
                with self.assertRaisesRegex(ValueError, "zero-exposure"):
                    experiment.score(data, key)
                target["final"] = original


if __name__ == "__main__":
    unittest.main()
