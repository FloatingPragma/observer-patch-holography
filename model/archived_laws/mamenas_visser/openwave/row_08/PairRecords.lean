import Mathlib.Tactic

namespace OPH.MamenasVisser.PairRecords

/-- A commuting detector projector commutes with every finite branch word. -/
theorem word_preserves {R : Type*} [Monoid R] (p : R) (word : List R)
    (h : ∀ k ∈ word, p * k = k * p) : p * word.prod = word.prod * p := by
  induction word with
  | nil => simp
  | cons k ks ih =>
    have hk := h k (by simp)
    have hs := ih (fun x hx => h x (by simp [hx]))
    simpa only [List.prod_cons] using calc
      p * (k * ks.prod) = (p * k) * ks.prod := (mul_assoc _ _ _).symm
      _ = (k * p) * ks.prod := by rw [hk]
      _ = k * (p * ks.prod) := mul_assoc _ _ _
      _ = k * (ks.prod * p) := by rw [hs]
      _ = (k * ks.prod) * p := (mul_assoc _ _ _).symm

/-- Opposite mean readings do not imply an empty pair of local readings. -/
theorem cancellation_has_occupied_counterexample :
    (1 : ℤ) + (-1) = 0 ∧ (1 : ℤ) ≠ 0 ∧ (-1 : ℤ) ≠ 0 := by norm_num

end OPH.MamenasVisser.PairRecords
