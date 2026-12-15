import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-! A finite coupling on a unit step d. Let x and y be the scalar projections
of the two offsets X and Y along d and r the squared distance |Y-X|².
The pointwise premise is the expanded squared bound on d+Y-X.
Verify from RER Lean with lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TranslatedCentre.lean -/

namespace ReciprocalSeam.TranslatedCentre

open Finset

variable {n : ℕ} {w x y r : Fin n → ℝ}

/-- A common mean projection suffices, including centred profiles. -/
theorem bound {δ : ℝ} (hw : ∀ i, 0 ≤ w i) (one : ∑ i, w i = 1)
    (mean : ∑ i, w i * x i = ∑ i, w i * y i)
    (step : ∀ i, 1 + 2*(y i - x i) + r i ≤ (1+δ)^2) :
    ∑ i, w i * r i ≤ (1+δ)^2 - 1 := by
  have h : ∑ i, w i * r i ≤
      ∑ i, (((1+δ)^2-1) * w i + 2 * (w i * x i - w i * y i)) := by
    apply sum_le_sum
    intro i _
    linarith only [mul_le_mul_of_nonneg_left (step i) (hw i)]
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, sum_sub_distrib, one, mean] at h
  simpa using h

/-- A displacement gap bounds the probability of switching offsets. -/
theorem switch_bound {δ gap : ℝ} (hw : ∀ i, 0 ≤ w i) (one : ∑ i, w i = 1)
    (mean : ∑ i, w i * x i = ∑ i, w i * y i)
    (step : ∀ i, 1 + 2*(y i - x i) + r i ≤ (1+δ)^2)
    (hr : ∀ i, 0 ≤ r i) (events : Finset (Fin n))
    (sep : ∀ i ∈ events, gap^2 ≤ r i) :
    gap^2 * ∑ i ∈ events, w i ≤ (1+δ)^2 - 1 := by
  calc
    _ = ∑ i ∈ events, gap^2 * w i := mul_sum _ _ _
    _ ≤ ∑ i ∈ events, w i * r i := by
      apply sum_le_sum
      intro i hi
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_left (sep i hi) (hw i)
    _ ≤ ∑ i, w i * r i :=
      sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun i _ _ => mul_nonneg (hw i) (hr i))
    _ ≤ _ := bound hw one mean step

/-- With no extra speed, all positive-weight offsets are unchanged. -/
theorem rigid (hw : ∀ i, 0 ≤ w i) (one : ∑ i, w i = 1)
    (mean : ∑ i, w i * x i = ∑ i, w i * y i)
    (step : ∀ i, 1 + 2*(y i - x i) + r i ≤ 1)
    (hr : ∀ i, 0 ≤ r i) (j : Fin n) (pos : 0 < w j) : r j = 0 := by
  have h := bound (δ := 0) hw one mean (by simpa using step)
  have v : w j * r j ≤ ∑ i, w i * r i :=
    single_le_sum (f := fun i => w i * r i) (fun i _ => mul_nonneg (hw i) (hr i))
      (mem_univ j)
  by_contra ne
  have p := mul_pos pos (lt_of_le_of_ne (hr j) (Ne.symm ne))
  linarith only [p, v, h]

assert_no_sorry bound
assert_no_sorry switch_bound
assert_no_sorry rigid

end ReciprocalSeam.TranslatedCentre
