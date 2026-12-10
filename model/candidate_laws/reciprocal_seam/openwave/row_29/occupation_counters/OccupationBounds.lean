import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-! Pointwise bounds for the total occupation of any number of oscillator modes.
Taking expectations needs a finite second moment. No maximum occupation is imposed. -/

namespace ReciprocalSeam.OccupationCounters

/-- The first two factorial moments lower-bound the probability of total occupation one. -/
theorem one_lower (n : ℕ) :
    (n : ℝ) - (n : ℝ) * ((n : ℝ) - 1) ≤ (if n = 1 then (1 : ℝ) else 0) := by
  rcases n with _ | _ | k
  · norm_num
  · norm_num
  · simp only [Nat.cast_add, Nat.cast_one]
    have h : k + 1 + 1 ≠ 1 := by omega
    rw [if_neg h]
    nlinarith [mul_nonneg (Nat.cast_nonneg k : (0 : ℝ) ≤ k) (by positivity : (0 : ℝ) ≤ (k : ℝ) + 2)]

/-- A pair count upper-bounds the probability of any occupation of two or greater. -/
theorem two_upper (n : ℕ) :
    (if 2 ≤ n then (1 : ℝ) else 0) ≤ (n : ℝ) * ((n : ℝ) - 1) / 2 := by
  rcases n with _ | _ | k
  · norm_num
  · norm_num
  · simp only [Nat.cast_add, Nat.cast_one]
    rw [if_pos (show 2 ≤ k + 1 + 1 by omega)]
    nlinarith [sq_nonneg (k : ℝ), Nat.cast_nonneg (α := ℝ) k]

end ReciprocalSeam.OccupationCounters
