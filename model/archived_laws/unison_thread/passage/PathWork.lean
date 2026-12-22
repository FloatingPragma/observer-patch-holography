import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The index of a field reading includes its seam and close.
An exposure gives a signed weight at each later hand crossing.
The recorded paths, the physical unit and the noise event are external.
-/

namespace Thread.PathWork

open Finset

variable {I T : Type*} (s : Finset I) (x k : I → ℝ)

noncomputable def cost : ℝ := ∑ i ∈ s, (x i)^2 / 12

noncomputable def angle : ℝ := ∑ i ∈ s, (5/18 : ℝ) * k i * x i

/-- Retaining only strictly later crossings is encoded by zero coefficients.
A gradient projection can be transferred to the hand weights if it preserves
the pairing with this field. -/
theorem crossing (trips : Finset T) (weight : T → I → ℝ)
    (paired : (∑ i ∈ s, k i * x i) =
      ∑ i ∈ s, (∑ t ∈ trips, weight t i) * x i) :
    (5/18 : ℝ) * (∑ t ∈ trips, ∑ i ∈ s, weight t i * x i) = angle s x k := by
  rw [sum_comm]
  simp_rw [← sum_mul]
  rw [← paired, mul_sum]
  unfold angle
  exact sum_congr rfl fun i _ => by ring

/-- Exact variation for every step, including the linear phase and remainder. -/
theorem variation (z : ℝ) :
    cost s (fun i => x i + z * k i) =
      cost s x + 3 / 5 * z * angle s x k + z^2 * cost s k := by
  unfold cost angle
  rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun i _ => by ring

/-- A missed component can have positive kinetic cost. -/
theorem unseen (u : I → ℝ) (miss : (∑ i ∈ s, k i * u i) = 0) :
    angle s (fun i => x i + u i) k = angle s x k := by
  unfold angle
  simp_rw [mul_add, sum_add_distrib]
  have zero : ∑ i ∈ s, (5/18 : ℝ) * k i * u i = 0 := by
    simp_rw [mul_assoc, ← mul_sum, miss, mul_zero]
  rw [zero, add_zero]

/-- One calibrated contrast on a common set of readings gives a lower
bound on their cost, with no requirement to know the full signal. -/
theorem lower (y : I → ℝ) (δ : ℝ)
    (unit : (∑ i ∈ s, (k i)^2) = 1)
    (error : |∑ i ∈ s, k i * (y i - x i)| ≤ δ) :
    (max 0 ((∑ i ∈ s, k i * y i) - δ))^2 / 12 ≤ cost s x := by
  have cs := sum_sq_le_sum_mul_sum_of_sq_eq_mul
    (r := fun i => k i * x i) s
    (fun i _ => sq_nonneg (k i)) (fun i _ => sq_nonneg (x i))
    (fun i _ => mul_pow (k i) (x i) 2)
  rw [unit, one_mul] at cs
  simp_rw [mul_sub, sum_sub_distrib] at error
  have bound : max 0 ((∑ i ∈ s, k i * y i) - δ) ≤ |∑ i ∈ s, k i * x i| := by
    apply max_le (abs_nonneg _)
    apply le_trans _ (le_abs_self _)
    linarith [(abs_le.mp error).2]
  have h := pow_le_pow_left₀ (le_max_left _ _) bound 2
  rw [sq_abs] at h
  unfold cost
  simpa only [div_eq_mul_inv, ← sum_mul] using
    (div_le_div_of_nonneg_right (h.trans cs) (by positivity : (0 : ℝ) ≤ 12))

assert_no_sorry crossing
assert_no_sorry variation
assert_no_sorry unseen
assert_no_sorry lower

#print axioms crossing
#print axioms variation
#print axioms unseen
#print axioms lower

end Thread.PathWork
