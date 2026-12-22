import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.HandoffBalance

variable {ι : Type*}

/-- Every branch with a nonzero amplitude preserves the measured total material number. -/
def FixedCount (n : ι → ℕ) (A : ι → ι → ℂ) : Prop :=
  ∀ i j, n i ≠ n j → A i j = 0

theorem fixed_sum {n : ι → ℕ} {A B : ι → ι → ℂ}
    (a : FixedCount n A) (b : FixedCount n B) (s t : ℂ) :
    FixedCount n (fun i j => s * A i j + t * B i j) := by
  intro i j h
  simp [a i j h, b i j h]

/-- Applies to any fixed joint history, including one selected using previous public readings. -/
theorem fixed_composition [Fintype ι] {n : ι → ℕ} {A B : ι → ι → ℂ}
    (a : FixedCount n A) (b : FixedCount n B) :
    FixedCount n (fun i j => ∑ k, A i k * B k j) := by
  intro i j hij
  apply Finset.sum_eq_zero
  intro k _
  by_cases h : n i = n k
  · have hkj : n k ≠ n j := fun hk => hij (h.trans hk)
    simp [b k j hkj]
  · simp [a i k h]

theorem swap_count (i j : ℕ) : i + j = j + i := Nat.add_comm i j

/-- Work balances before and after transfer cannot identify an occupied-sector offset. -/
theorem offset_invisible (initial final delta : ℝ) (nin nout : ℕ) (h : nin = nout) :
    (final + delta * nout) - (initial + delta * nin) = final - initial := by
  rw [h]
  ring

/-- A calorimetric erasure contrasts sectors of different total number; its offset is observable. -/
theorem offset_in_emission (occ blank delta : ℝ) :
    (occ + delta) - blank = (occ - blank) + delta := by ring

end OPH.MamenasVisser.HandoffBalance
