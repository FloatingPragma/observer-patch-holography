import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A local optical gain from three consecutive magnetic comparisons.
The two electric circulations c₀ and c₁ use the same orientation and
no extra driving between them. The spatial contrast d sums the
differences between this face and its neighbours at the middle appointment.
All readings are in counter divisions.
-/
set_option autoImplicit false

namespace ApertureGain

theorem eliminate {b₀ b₁ b₂ c₀ c₁ g d : ℝ}
    (first : 3 * (b₁ - b₀) = -g * c₀)
    (second : 3 * (b₂ - b₁) = -g * c₁)
    (spatial : 3 * (c₁ - c₀) = d) :
    -9 * (b₂ - 2*b₁ + b₀) = g * d := by
  rw [← spatial]
  linarith only [first, second]

theorem identifiable {F : Type*} (g k x d : F → ℝ)
    (contrast : ∀ i, d i ≠ 0)
    (one : ∀ i, x i = g i * d i)
    (two : ∀ i, x i = k i * d i) :
    g = k := by
  funext i
  exact mul_right_cancel₀ (contrast i) ((one i).symm.trans (two i))

/-- Orient each contrast by its observed sign. The numerator error is
at most 9(1+2+1)/2 and the denominator error is at most the degree m
for readings at half-division accuracy. -/
theorem interval {a b g x d m : ℝ}
    (positive : 0 ≤ g) (resolved : m < b) (degree : 0 ≤ m)
    (law : x = g * d)
    (lo : a - 18 ≤ x) (hi : x ≤ a + 18)
    (low : b - m ≤ d) (high : d ≤ b + m) :
    (a - 18) / (b + m) ≤ g ∧ g ≤ (a + 18) / (b - m) := by
  constructor
  · apply (div_le_iff₀ (by linarith only [resolved, degree] : 0 < b + m)).mpr
    exact (lo.trans_eq law).trans (mul_le_mul_of_nonneg_left high positive)
  · apply (le_div_iff₀ (sub_pos.mpr resolved)).mpr
    exact (mul_le_mul_of_nonneg_left low positive).trans (law.symm.trans_le hi)

assert_no_sorry eliminate
assert_no_sorry identifiable
assert_no_sorry interval
#print axioms eliminate
#print axioms identifiable
#print axioms interval

end ApertureGain
