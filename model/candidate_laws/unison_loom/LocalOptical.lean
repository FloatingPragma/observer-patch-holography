import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Electric response with a separately bounded initial gain at every corner.
The analytic trace bounds, archive identifications and probability statements
are separate. -/
namespace Loom.LocalOptical
open Finset

/-- The other endpoint contributes with the same sign after orientation. -/
theorem initial {b a other noise read margin : ℝ} (ha : 0 < a)
    (pos : 0 ≤ other) (observed : read = a*b + other + noise)
    (good : -margin ≤ noise) : b ≤ (read+margin)/a := by
  apply (le_div_iff₀ ha).mpr
  rw [mul_comm]
  linarith

variable {T I : Type*} [Fintype T] [Fintype I]

/-- T indexes later electric readings, I pairs a corner with an increment.
D includes accumulation and incidence. An unknown offset drops out. -/
theorem move (w base : T → ℝ) (D : T → I → ℝ) (x : I → ℝ)
    (zero : ∑ t, w t * base t = 0) :
    ∑ t, w t * (base t + ∑ i, D t i * x i) =
    ∑ i, (∑ t, w t * D t i) * x i := by
  simp_rw [mul_add, sum_add_distrib, zero, zero_add, Finset.mul_sum,
    Finset.sum_mul, mul_assoc]
  rw [sum_comm]

/-- Bound every allowed future trace and every nonnegative kick multiplier.
No equation for transporting the loop trace is required. -/
theorem envelope (w b z cap : I → ℝ) (K : ℝ)
    (pos : ∀ i, 0 ≤ b i) (small : ∀ i, b i ≤ cap i)
    (bounded : ∀ i, |z i| ≤ K) :
    |∑ i, w i * (b i * z i)| ≤ ∑ i, |w i| * (cap i * K) := by
  refine (abs_sum_le_sum_abs _ _).trans ?_
  apply sum_le_sum
  intro i _
  rw [abs_mul, abs_mul, abs_of_nonneg (pos i)]
  exact mul_le_mul_of_nonneg_left
    (mul_le_mul (small i) (bounded i) (abs_nonneg _) ((pos i).trans (small i)))
    (abs_nonneg _)

/-- A violation forces a violation of the response bound or noise budget. -/
theorem exclusion {reading mean error limit cutoff : ℝ}
    (close : reading = mean + error) (bounded : |mean| ≤ limit)
    (large : limit + cutoff < reading) : cutoff < error := by
  linarith [(le_abs_self mean).trans bounded]

/-- If the comoving optical step contracts faster than the tested
envelope, the remaining calibration must grow at least as fast as
the rate difference at a violating corner. -/
theorem calibration {a b h g n : ℝ} (pos : 0 < a)
    (excess : a * Real.exp (-g*n) < b * Real.exp (-h*n)) :
    Real.exp ((h-g)*n) < b/a := by
  apply (lt_div_iff₀ pos).mpr
  apply lt_of_mul_lt_mul_right _ (Real.exp_pos (-h*n)).le
  rw [mul_right_comm, ← Real.exp_add, show (h-g)*n + -h*n = -g*n by ring,
      mul_comm _ a]
  exact excess

assert_no_sorry initial
assert_no_sorry move
assert_no_sorry envelope
assert_no_sorry exclusion
assert_no_sorry calibration
end Loom.LocalOptical
