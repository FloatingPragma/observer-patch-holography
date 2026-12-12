import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A certificate for all *other* spectral lines after one measured transition
is removed. No condition on how much of the signal that transition carries. -/

namespace ReciprocalSeam.Spatial
variable {ι : Type*} {J : Finset ι} {w d : ι → ℝ} {D : ℝ}

theorem tangent (hw : ∀ i ∈ J, 0 ≤ w i) (hd : ∀ i ∈ J, 0 < d i) (a : ℝ) :
    (∑ i ∈ J, (2 * a * w i - a^2 * (d i * w i))) ≤ ∑ i ∈ J, w i / d i := by
  refine Finset.sum_le_sum fun i hi => ?_
  rw [le_div_iff₀ (hd i hi)]
  nlinarith only [mul_nonneg (hw i hi) (sq_nonneg (1 - a * d i))]

theorem moment_lower (hw : ∀ i ∈ J, 0 ≤ w i) (hd : ∀ i ∈ J, 0 < d i)
    (hp : 0 < ∑ i ∈ J, d i * w i) :
    (∑ i ∈ J, w i)^2 / (∑ i ∈ J, d i * w i) ≤ ∑ i ∈ J, w i / d i := by
  have h := tangent hw hd ((∑ i ∈ J, w i) / (∑ i ∈ J, d i * w i))
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at h
  refine le_trans ?_ h
  apply le_of_eq
  field_simp
  ring

theorem moment_upper (hw : ∀ i ∈ J, 0 ≤ w i) (hp : 0 < D)
    (hd : ∀ i ∈ J, D ≤ d i) :
    (∑ i ∈ J, w i / d i) ≤ (∑ i ∈ J, w i) / D := by
  rw [div_eq_mul_inv, Finset.sum_mul]
  simp only [← div_eq_mul_inv]
  exact Finset.sum_le_sum fun i hi => div_le_div_of_nonneg_left (hw i hi) hp (hd i hi)

/-- The discrete reflection maps a site at i to link 9-i.
    Here u and v denote an output row and its opposite-bias reflection.
    Replacing a missing prefix by the complement loses no linear reading. -/
theorem reflected_prefix (u v : ℕ → ℝ) (h : ∀ i < 10, u i = v (9-i)) :
    (∑ i ∈ Finset.range 3, u i) =
    (∑ i ∈ Finset.range 10, u i) - (∑ i ∈ Finset.range 7, v i) ∧
    (∑ i ∈ Finset.range 8, u i) =
    (∑ i ∈ Finset.range 10, u i) - (∑ i ∈ Finset.range 2, v i) := by
  simp only [Finset.sum_range_succ, Finset.sum_range_zero]
  rw [h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide),
    h 7 (by decide), h 8 (by decide), h 9 (by decide)]
  constructor <;> ring
assert_no_sorry tangent
assert_no_sorry moment_lower
assert_no_sorry moment_upper
assert_no_sorry reflected_prefix
end ReciprocalSeam.Spatial
