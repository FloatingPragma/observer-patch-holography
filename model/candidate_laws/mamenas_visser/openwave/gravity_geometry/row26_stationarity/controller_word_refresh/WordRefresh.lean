import Mathlib.Tactic

namespace OPH.MamenasVisser.WordRefresh

/-- Exporting a record to a blank preserves the word and leaves a blank
at the previous address. The reverse exchange recovers the input. -/
theorem exported_record_retained {A : Type*} (record blank : A) :
    Prod.swap (record, blank) = (blank, record) ∧
      Prod.swap (Prod.swap (record, blank)) = (record, blank) := by
  constructor <;> rfl

/-- Sum the measured work and heat over every recorded stroke. -/
theorem stroke_balance (n : ℕ) (energy work heat : ℕ → ℝ)
    (step : ∀ i < n, work i + heat i = energy (i + 1) - energy i) :
    (∑ i ∈ Finset.range n, (work i + heat i)) = energy n - energy 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih (fun i hi => step i (Nat.lt_succ_of_lt hi)), step n (Nat.lt_succ_self n)]
    ring

/-- When the material and memory end on the original energy floor, a
difference in supplied work is a difference in exported heat. -/
theorem reset_heat_difference (w₁ q₁ w₂ q₂ : ℝ)
    (first : w₁ + q₁ = 0) (second : w₂ + q₂ = 0) :
    w₁ - w₂ = q₂ - q₁ := by linarith

end OPH.MamenasVisser.WordRefresh
