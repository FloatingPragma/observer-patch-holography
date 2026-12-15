import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

/-! Finite inversion of the first variations of a scalar potential.
The triangular response, nonzero diagonal and measurement precision are
hypotheses. No identifications of field, metric, perturbation or propagation
are assumed to follow from the finite algebra. Use n = N + 1 settings. -/

namespace ReciprocalSeam.InsideMetric

noncomputable section

variable {n : ℕ} (M : Fin n → Fin n → ℝ) (c : Fin n → ℝ)

def slope (i : Fin n) : ℝ := ∑ j, M i j * c j

/-- One step of descending substitution. In an upper triangular matrix the
sum on the right contributes only for indices strictly larger than i. -/
theorem row_bound (i : Fin n) :
    |M i i| * |c i| ≤ |slope M c i| +
        ∑ j ∈ Finset.univ.erase i, |M i j| * |c j| := by
  have eq : M i i * c i =
      slope M c i - ∑ j ∈ Finset.univ.erase i, M i j * c j := by
    unfold slope
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i), add_sub_cancel_left]
  rw [← abs_mul, eq]
  apply (abs_sub _ _).trans
  apply add_le_add le_rfl
  simpa only [abs_mul] using
    (Finset.abs_sum_le_sum_abs (fun j => M i j * c j) (Finset.univ.erase i))

/-- A certified set of upper bounds B can be computed from the last row
up by dividing the left side of budget by the absolute diagonal. -/
theorem stability (ε B : Fin n → ℝ)
    (upper : ∀ i j, j < i → M i j = 0)
    (diagonal : ∀ i, M i i ≠ 0)
    (readings : ∀ i, |slope M c i| ≤ ε i)
    (budget : ∀ i, ε i + (∑ j ∈ Finset.univ.erase i, |M i j| * B j)
      ≤ |M i i| * B i) : ∀ i, |c i| ≤ B i := by
  classical
  intro k
  by_contra hk
  let bad := Finset.univ.filter (fun i => B i < |c i|)
  have hb : bad.Nonempty := ⟨k, Finset.mem_filter.mpr ⟨Finset.mem_univ _, lt_of_not_ge hk⟩⟩
  let i := bad.max' hb
  have hi : B i < |c i| := (Finset.mem_filter.mp (bad.max'_mem hb)).2
  apply (mul_lt_mul_of_pos_left hi (abs_pos.mpr (diagonal i))).not_ge
  refine (row_bound M c i).trans (le_trans (add_le_add (readings i) ?_) (budget i))
  apply Finset.sum_le_sum
  intro j hj
  rcases lt_or_gt_of_ne (Finset.mem_erase.mp hj).1 with h | h
  · simp [upper i j h]
  apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
  by_contra hbad
  have hm : j ∈ bad := Finset.mem_filter.mpr ⟨Finset.mem_univ _, lt_of_not_ge hbad⟩
  exact h.not_ge (bad.le_max' j hm)

theorem all_zero (upper : ∀ i j, j < i → M i j = 0)
    (diagonal : ∀ i, M i i ≠ 0)
    (nulls : ∀ i, slope M c i = 0) : ∀ i, c i = 0 := by
  have bounds := stability M c (fun _ => 0) (fun _ => 0) upper diagonal
    (by intro i; simp [nulls i]) (by intro i; simp)
  exact fun i => abs_eq_zero.mp (le_antisymm (bounds i) (abs_nonneg _))

/-- The same argument compares two models using the same response matrix. -/
theorem unique (d : Fin n → ℝ) (upper : ∀ i j, j < i → M i j = 0)
    (diagonal : ∀ i, M i i ≠ 0)
    (same : ∀ i, slope M c i = slope M d i) : c = d := by
  have nulls : ∀ i, slope M (fun j => c j - d j) i = 0 := by
    intro i
    simpa only [slope, mul_sub, Finset.sum_sub_distrib] using sub_eq_zero.mpr (same i)
  exact funext (fun i => sub_eq_zero.mp (all_zero M _ upper diagonal nulls i))

assert_no_sorry row_bound
assert_no_sorry stability
assert_no_sorry all_zero
assert_no_sorry unique

end
end ReciprocalSeam.InsideMetric
