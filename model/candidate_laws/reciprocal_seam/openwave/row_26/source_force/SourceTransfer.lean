import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.SourceForce

/-- Both probes put the same half-empty, half-single marginal at the
only source contact. Sum independently weighed material energies on it. -/
theorem installed_source_contrast :
    (((115/4 + 81/4)/2) - ((15/4 + 49/4)/2) : ℝ) = 33/2 := by norm_num

/-- A common impulse includes the same signed current change in both tag
encodings. Opposite ordinary contact terms cancel in their mean. -/
theorem common_impulse (common a b : ℝ)
    (ha : a = common - 17) (hb : b = common + 17) :
    common = (a+b)/2 := by linarith

theorem measured_common (common : ℝ)
    (ha : (-17 : ℝ) = common-17) : common = 0 := by linarith

/-- Translating the mouth to its next station loses its hopping matrix
element to the guard. Any extension on the one-dimensional complement of
the six calibrated ring positions acts there by one phase. -/
theorem guard_phase_cannot_restore_translation (phase : ℂ) (h : phase ≠ 0) :
    (0 : ℂ) - phase * (-1/2) ≠ 0 := by
  intro equal
  apply h
  linear_combination 2 * equal

/-- With a homogeneous log-length deformation, properly normalized
integrated pressure is minus the energy derivative. Identical unstretched
energies with different strain derivatives give different active masses. -/
theorem static_pressure_choice (a : ℝ) :
    (33/2 : ℝ) - a*(33/2) = (1-a)*(33/2) := by ring

noncomputable def materialDifference (a strain : ℝ) := Real.exp (a*strain) * (33/2)

theorem same_reference_all_strain_responses (a : ℝ) :
    materialDifference a 0 = 33/2 := by simp [materialDifference]

theorem native_reference_does_not_fix_active_mass (a : ℝ) :
    materialDifference a 0 - deriv (materialDifference a) 0 = (1-a)*(33/2) := by
  have hlin : HasDerivAt (fun x : ℝ => a*x) a 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).const_mul a
  have h : HasDerivAt (materialDifference a) (a*(33/2)) 0 := by
    simpa [materialDifference] using hlin.exp.mul_const (33/2 : ℝ)
  rw [h.deriv, same_reference_all_strain_responses]
  ring

assert_no_sorry same_reference_all_strain_responses
assert_no_sorry native_reference_does_not_fix_active_mass
assert_no_sorry installed_source_contrast
assert_no_sorry common_impulse
assert_no_sorry measured_common
assert_no_sorry guard_phase_cannot_restore_translation
assert_no_sorry static_pressure_choice
end OPH.ReciprocalSeam.SourceForce
