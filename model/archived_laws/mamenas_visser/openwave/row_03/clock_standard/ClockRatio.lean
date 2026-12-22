import Mathlib

namespace OPH.MamenasVisser.ClockRatio

/-- A common per-visit response fixes total accumulated time even when the
booked seam and its axis change. The measured increments are unsigned. -/
theorem held_clock_ratio {W : Type*} (word : List W) (a b : W → ℝ) (rate : ℝ)
    (common : ∀ w, a w = rate * b w) :
    (word.map a).sum = rate * (word.map b).sum := by
  induction word with
  | nil => simp
  | cons w ws ih => simp [common w, ih, mul_add]

/-- Observational equivalence leaves a hidden host-referenced energy
undetermined whenever two realizations assign different values to it. -/
theorem energy_not_identified {R : Type*} (r₁ r₂ : R) (E ε : ℝ)
    (same : r₁ = r₂) (visible : ε ≠ 0) :
    ¬ ∃ read : R → ℝ, read r₁ = E ∧ read r₂ = E + ε := by
  rintro ⟨read, h₁, h₂⟩
  rw [same] at h₁
  apply visible
  linarith

end OPH.MamenasVisser.ClockRatio
