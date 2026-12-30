import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace RadiatedPhase.ClockedIntensity

/-- Real coordinates include both quadratures, with the square root of any
common nonnegative gain absorbed into each coordinate. A fixed reference
amplitude is allowed since the drive equality is affine. -/
theorem intensity_gap {ι : Type*} (s : Finset ι) (a b c : ι → ℝ)
    (mid : ∀ j ∈ s, 2 * c j = a j + b j) :
    (∑ j ∈ s, (a j)^2) + (∑ j ∈ s, (b j)^2) - 2*(∑ j ∈ s, (c j)^2) =
    ∑ j ∈ s, (a j - b j)^2 / 2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl (fun j hj => ?_)
  have h : c j = (a j + b j)/2 := by linarith [mid j hj]
  rw [h]
  ring

/-- Any common affine amplitude and positive quadratic readout have
nonnegative count gap at any gate or union of gates. -/
theorem gate_convex {ι : Type*} (s : Finset ι) (a b c : ι → ℝ)
    (mid : ∀ j ∈ s, 2 * c j = a j + b j) :
    2*(∑ j ∈ s, (c j)^2) ≤ (∑ j ∈ s, (a j)^2) + ∑ j ∈ s, (b j)^2 := by
  have nonneg : 0 ≤ ∑ j ∈ s, (a j - b j)^2 / 2 :=
    Finset.sum_nonneg (fun i _ => div_nonneg (sq_nonneg _) (by norm_num))
  linarith [intensity_gap s a b c mid]

/-- Simultaneous absolute count error at a gate with readings 1,0,1. -/
theorem count_error {a b c e : ℝ} (convex : 2*c ≤ a+b)
    (A : a ≤ 1+e) (B : b ≤ e) (C : 1-e ≤ c) : 1/4 ≤ e := by
  linarith

/-- Equal totals force every amplitude to agree across both endpoint drives. -/
theorem equal_totals {ι : Type*} (s : Finset ι) (a b c : ι → ℝ)
    (mid : ∀ j ∈ s, 2 * c j = a j + b j)
    (same : (∑ j ∈ s, (a j)^2) + (∑ j ∈ s, (b j)^2) = 2*(∑ j ∈ s, (c j)^2)) :
    ∀ j ∈ s, a j = b j := by
  have sumZero : (∑ j ∈ s, (a j - b j)^2 / 2) = 0 := by
    linarith [intensity_gap s a b c mid]
  have parts := (Finset.sum_eq_zero_iff_of_nonneg
    (fun j (_ : j ∈ s) => div_nonneg (sq_nonneg (a j - b j)) (by norm_num : (0:ℝ) ≤ 2))).mp sumZero
  intro j hj
  nlinarith [parts j hj, sq_nonneg (a j - b j)]

end RadiatedPhase.ClockedIntensity
