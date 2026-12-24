import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Consequences of a conditional comparison of one modular increment.
The source counts, the hand model and the detector hypotheses are separate. -/
namespace Loom.PolarityClock
open Finset

/-- Difference of electric kinetic terms along the central generator.
The old electric contribution y includes the force at this appointment. -/
theorem difference (y j k : ℝ) :
    ((y+j)^2-(y+k)^2)/12 =
    (j^2-k^2)/12 + (j-k)*y/6 := by ring

/-- A finite sum of squared phase shifts controls the lost squared
overlap of the full hand preparation for any readout. -/
theorem shift_budget {ι : Type*} (s : Finset ι) (a : ι → ℝ) :
    1 - ∏ i ∈ s, (Real.cos (a i / 2))^2 ≤ (∑ i ∈ s, (a i)^2)/4 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [prod_insert hi, sum_insert hi]
    have c : 1 - (Real.cos (a i / 2))^2 ≤ (a i)^2 / 4 := by
      have h : (Real.sin (a i / 2))^2 ≤ (a i / 2)^2 := Real.sin_sq_le_sq
      nlinarith [Real.sin_sq_add_cos_sq (a i / 2)]
    have r : 0 ≤ 1 - (Real.cos (a i / 2))^2 := by
      nlinarith [Real.sin_sq_add_cos_sq (a i / 2), sq_nonneg (Real.sin (a i / 2))]
    have u : (∏ j ∈ s, (Real.cos (a j / 2))^2) ≤ 1 := by
      apply prod_le_one
      · exact fun _ _ => sq_nonneg _
      · intro j _
        nlinarith [Real.sin_sq_add_cos_sq (a j / 2), sq_nonneg (Real.sin (a j / 2))]
    linarith [mul_nonneg r (sub_nonneg.mpr u)]

/-- Supply the squared-overlap bound on equal-prior decision success.
The estimate is uniform over a common underlying unshifted clock. -/
theorem decision {ι : Type*} (s : Finset ι) (a : ι → ℝ) (p : ℝ)
    (test : (2*p-1)^2 ≤ 1 - ∏ i ∈ s, (Real.cos (a i / 2))^2) :
    (4*(p-1/2))^2 ≤ ∑ i ∈ s, (a i)^2 := by
  nlinarith [shift_budget s a]

assert_no_sorry difference
assert_no_sorry shift_budget
assert_no_sorry decision

end Loom.PolarityClock
