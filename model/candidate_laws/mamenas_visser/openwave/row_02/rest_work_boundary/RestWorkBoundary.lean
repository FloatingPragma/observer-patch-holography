import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.RestWorkBoundary

/-- A terminal outcome outside the enrolled number sector has zero amplitude,
including after a finite number-preserving branch with arbitrary spectators. -/
theorem outside_sector {I : Type*} [Fintype I]
    (number : I → ℕ) (branch : I → I → ℂ) (input : I → ℂ)
    (start : ℕ) (terminal : I) (different : number terminal ≠ start)
    (preserves : ∀ i j, number i ≠ number j → branch i j = 0)
    (prepared : ∀ i, number i ≠ start → input i = 0) :
    (∑ i, branch terminal i * input i) = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  by_cases h : number i = start
  · rw [preserves terminal i (fun same => different (same.trans h)), zero_mul]
  · rw [prepared i h, mul_zero]

/-- A phase depending only on the complete inventory commutes with every
number-preserving branch. -/
theorem count_block_phase {I : Type*} (number : I → ℕ) (branch : I → I → ℂ)
    (phase : ℕ → ℂ) (preserves : ∀ i j, number i ≠ number j → branch i j = 0)
    (i j : I) :
    phase (number i) * branch i j = branch i j * phase (number j) := by
  by_cases same : number i = number j
  · rw [same, mul_comm]
  · rw [preserves i j same, mul_zero, zero_mul]

/-- A phase centre cancels from an observer's probability on a fixed sector. -/
theorem fixed_sector_probability (phase amplitude : ℂ)
    (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * amplitude) = Complex.normSq amplitude := by
  rw [Complex.normSq_mul, unit, one_mul]

/-- The same offset cancels from a closed fixed-inventory energy transfer.
If the work is instead compared across different total loads, its second
difference is exactly the undetermined shift below. -/
theorem fixed_inventory_work (initial final : ℝ) (f : ℕ → ℝ)
    (before after : ℕ) (same : before = after) :
    (final + f after) - (initial + f before) = final - initial := by
  rw [same]
  ring

theorem difference_shift (blank onlyA onlyB both : ℝ) (f : ℕ → ℝ) :
    (both + f 2) - (onlyA + f 1) - (onlyB + f 1) + (blank + f 0) =
      (both - onlyA - onlyB + blank) + (f 2 - 2 * f 1 + f 0) := by
  ring

/-- A positive single-copy anchor needs two independently controlled margins.
These are the connected work and the difference between the two single loads. -/
theorem pair_ratio_error (blank onlyA onlyB both : ℝ)
    (positive : 0 < onlyA - blank) :
    |(both - blank) / (onlyA - blank) - 2| ≤
      (|both - onlyA - onlyB + blank| + |onlyB - onlyA|) / (onlyA - blank) := by
  have form :
      (both - blank) / (onlyA - blank) - 2 =
      ((both - onlyA - onlyB + blank) + (onlyB - onlyA)) / (onlyA - blank) := by
    field_simp
    ring
  rw [form, abs_div, abs_of_pos positive]
  exact div_le_div_of_nonneg_right (abs_add_le ..) positive.le

end OPH.MamenasVisser.RestWorkBoundary
