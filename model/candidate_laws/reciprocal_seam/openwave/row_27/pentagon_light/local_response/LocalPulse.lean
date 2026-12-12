import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Two adjacent local records at one frequency give a cosine moment.
A pointwise approximation transfers to the complete finite packet.
The spectral gap and the approximation bound are separate inputs.
-/
set_option autoImplicit false

namespace LocalPulse

open Finset Real

theorem cosine (x d : ℝ) (nonzero : cos d ≠ 0) :
    (cos (x+d)/cos d + cos (x-d)/cos d)/2 = cos x := by
  rw [cos_add, cos_sub]
  field_simp
  ring

/-- Every positive frequency of the h=1/3 step. -/
theorem mode (x l : ℝ) (angle : cos x = 1-l/18) :
    (3*sin x)^2 = l*(1-l/36) := by
  nlinarith [show sin x ^ 2 = 1 - (1-l/18)^2 by
    rw [← angle]
    linarith [sin_sq_add_cos_sq x]]

/-- A constant signed impulse has no weight in any retained moment. -/
theorem eliminate {I : Type*} [Fintype I] (w : I → ℝ) (a : ℝ) :
    ∑ i, w i * (a-a) = 0 := by simp

/-- A unit pair has spectral mass at most two. -/
theorem transfer {I : Type*} [Fintype I] (p f g : I → ℝ)
    (pos : ∀ i, 0 ≤ p i) (mass : ∑ i, p i ≤ 2)
    {ε : ℝ} (eps : 0 ≤ ε) (gap : ∀ i, |f i-g i| ≤ ε) :
    |(∑ i, p i*f i) - (∑ i, p i*g i)| ≤ 2*ε := by
  simp_rw [← sum_sub_distrib, ← mul_sub]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  calc
    ∑ i, |p i * (f i - g i)| ≤ ∑ i, p i*ε := by
      apply sum_le_sum
      intro i _
      rw [abs_mul, abs_of_nonneg (pos i)]
      exact mul_le_mul_of_nonneg_left (gap i) (pos i)
    _ = (∑ i, p i)*ε := by rw [sum_mul]
    _ ≤ 2*ε := mul_le_mul_of_nonneg_right mass eps

assert_no_sorry cosine
assert_no_sorry mode
assert_no_sorry eliminate
assert_no_sorry transfer
#print axioms cosine
#print axioms mode
#print axioms eliminate
#print axioms transfer
end LocalPulse
