import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.LocalSpectrum

/-- Comparing a bounded-error receiver record with an exact annihilating
filter preserves a uniform absolute error even after many previous writes. -/
theorem filtered_read {n : ℕ} (w actual observed : Fin n → ℝ) {ε : ℝ}
    (h : ∀ j, |observed j - actual j| ≤ ε) :
    |(∑ j, w j * observed j) - ∑ j, w j * actual j| ≤ (∑ j, |w j|) * ε := by
  rw [← Finset.sum_sub_distrib, Finset.sum_mul]
  calc
    _ ≤ ∑ j, |w j * observed j - w j * actual j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ _ := Finset.sum_le_sum (fun j _ => by
      rw [← mul_sub, abs_mul]
      exact mul_le_mul_of_nonneg_left (h j) (abs_nonneg _))

/-- A common scale cancels from the elementary-symmetric ratio for the
first three nonconstant round-sphere angular eigenvalues. -/
theorem round_ratio (scale : ℝ) (nonzero : scale ≠ 0) :
    ((2*scale)*(6*scale) + (2*scale)*(12*scale) + (6*scale)*(12*scale)) /
      (2*scale+6*scale+12*scale)^2 = 27/100 := by
  field_simp
  ring

/-- The same known launch opportunities produce four recoverable choices per
event whenever a receiver's own recorded history is a left inverse. -/
theorem record_count {n : ℕ} {R : Type*} (send : (Fin n → Fin 4) → R)
    (read : R → (Fin n → Fin 4)) (recovers : ∀ w, read (send w) = w) :
    Function.Injective send ∧ Fintype.card (Fin n → Fin 4) = 4^n := by
  exact ⟨Function.LeftInverse.injective recovers, by simp⟩

assert_no_sorry filtered_read
assert_no_sorry round_ratio
assert_no_sorry record_count
end OPH.ReciprocalSeam.LocalSpectrum
