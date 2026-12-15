import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two finite weighted readings of the same release residual. The first
quadrature uses w and the second wρ. Only w needs to be positive. The
sign alignment is a hypothesis on the samples. Neither the identification
of the two readings nor interpolation between samples is proved here. -/
namespace ReciprocalSeam.TwoAngles

variable {ι : Type*} (s : Finset ι) (w ρ d : ι → ℝ) (c : ℝ)

theorem difference :
    ∑ i ∈ s, w i * ((ρ i - c) * d i) =
      (∑ i ∈ s, w i * ρ i * d i) - c * ∑ i ∈ s, w i * d i := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- At an exact match, any nonzero residual must be at the cutoff. -/
theorem support (hw : ∀ i ∈ s, 0 < w i)
    (align : ∀ i ∈ s, 0 ≤ (ρ i - c) * d i)
    (first : ∑ i ∈ s, w i * d i = 0)
    (second : ∑ i ∈ s, w i * ρ i * d i = 0) :
    ∀ i ∈ s, (ρ i - c) * d i = 0 := by
  have pos : ∀ i ∈ s, 0 ≤ w i * ((ρ i - c) * d i) :=
    fun i hi => mul_nonneg (hw i hi).le (align i hi)
  have zero := difference s w ρ d c
  rw [first, second, mul_zero, sub_zero] at zero
  intro i hi
  have h := (Finset.sum_eq_zero_iff_of_nonneg pos).mp zero i hi
  exact (mul_eq_zero.mp h).resolve_left (hw i hi).ne'

theorem exact_match (hw : ∀ i ∈ s, 0 < w i)
    (align : ∀ i ∈ s, 0 ≤ (ρ i - c) * d i)
    (cutoff : ∀ i ∈ s, (ρ i - c) * d i = 0 → d i = 0)
    (first : ∑ i ∈ s, w i * d i = 0)
    (second : ∑ i ∈ s, w i * ρ i * d i = 0) :
    ∀ i ∈ s, d i = 0 :=
  fun i hi => cutoff i hi (support s w ρ d c hw align first second i hi)

/-- Near a cutoff, even a large residual may carry little weight. -/
theorem stability (align : ∀ i ∈ s, 0 ≤ (ρ i - c) * d i) :
    ∑ i ∈ s, w i * |ρ i - c| * |d i| ≤
      |∑ i ∈ s, w i * ρ i * d i| + |c| * |∑ i ∈ s, w i * d i| := by
  calc
    _ = ∑ i ∈ s, w i * ((ρ i - c) * d i) := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [mul_assoc, ← abs_mul, abs_of_nonneg (align i hi)]
    _ ≤ _ := by
      rw [difference, ← abs_mul]
      exact (le_abs_self _).trans (abs_sub _ _)

assert_no_sorry difference
assert_no_sorry support
assert_no_sorry exact_match
assert_no_sorry stability

end ReciprocalSeam.TwoAngles
