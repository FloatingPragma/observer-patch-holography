import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ReturnBalance

/-- Unordered daughter readings from the parent and the magnitude of
the daughter gap. Neither daughter is assumed neutral. -/
theorem parent_gap (u l d : ℝ) (additive : d = u + l)
    (gap : |d| = |u - l|) (unit : d ≠ 0) :
    ((u = d ∧ l = 0) ∨ (u = 0 ∧ l = d)) ∧
      u ≠ d / 2 ∧ l ≠ d / 2 := by
  rcases abs_eq_abs.mp gap with pos | neg
  · refine ⟨Or.inl ⟨by linarith, by linarith⟩, ?_, ?_⟩ <;>
      intro half <;> apply unit <;> linarith
  · refine ⟨Or.inr ⟨by linarith, by linarith⟩, ?_, ?_⟩ <;>
      intro half <;> apply unit <;> linarith

/-- Every additive comparison of sharp signed counts in this family is
integral in parent units, whichever daughter carries the parent charge. -/
theorem parent_integer (u l d : ℝ) (additive : d = u + l)
    (gap : |d| = |u - l|) (unit : d ≠ 0) (m n k : ℤ) :
    ∃ z : ℤ, m * u + n * l + k * d = (z : ℝ) * d := by
  rcases (parent_gap u l d additive gap unit).1 with ⟨hu, hl⟩ | ⟨hu, hl⟩
  · refine ⟨m + k, ?_⟩
    rw [hu, hl, Int.cast_add]
    ring
  · refine ⟨n + k, ?_⟩
    rw [hu, hl, Int.cast_add]
    ring

/-- Two complementary integral cuts exhausting the parent differ by at
least one full parent unit for either orientation of the electrodes. -/
theorem parent_two_cuts (a b d : ℝ) (unit : d ≠ 0)
    (left : ∃ m : ℤ, a = (m : ℝ) * d) (right : ∃ n : ℤ, b = (n : ℝ) * d)
    (exhaust : a + b = d) : |d| ≤ |a - b| := by
  obtain ⟨m, ha⟩ := left
  obtain ⟨n, hb⟩ := right
  have hsum : ((m : ℝ) + (n : ℝ)) * d = 1 * d := by
    rw [add_mul, ← ha, ← hb, exhaust, one_mul]
  have counts : m + n = 1 := by
    exact_mod_cast (mul_right_cancel₀ unit hsum)
  have apart : 1 ≤ |(m : ℝ) - (n : ℝ)| := by
    rcases (show 1 ≤ m - n ∨ 1 ≤ n - m by omega) with lo | hi
    · have h : 1 ≤ (m : ℝ) - (n : ℝ) := by exact_mod_cast lo
      exact h.trans (le_abs_self _)
    · have h : 1 ≤ (n : ℝ) - (m : ℝ) := by exact_mod_cast hi
      linarith [neg_le_abs ((m : ℝ) - (n : ℝ))]
  rw [ha, hb, ← sub_mul, abs_mul]
  simpa only [one_mul] using mul_le_mul_of_nonneg_right apart (abs_nonneg d)

end ReciprocalSeam.ReturnBalance

#print axioms ReciprocalSeam.ReturnBalance.parent_gap
#print axioms ReciprocalSeam.ReturnBalance.parent_integer
#print axioms ReciprocalSeam.ReturnBalance.parent_two_cuts
