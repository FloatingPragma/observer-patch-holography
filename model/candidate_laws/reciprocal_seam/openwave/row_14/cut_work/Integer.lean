import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CutWork

/-- Completing a whole square with the crossed contribution removed
by the measured orthogonality. -/
theorem decomposition (inner total free cross : ℝ)
    (split : total = inner + 2*cross + free) (zero : cross = 0)
    (pos : 0 ≤ free) : total = inner + free ∧ inner ≤ total := by
  constructor <;> linarith

/-- One integral circulation has minimum at one of the two neighbours
of the real optimum. x is displacement from the lower neighbour and
r is the location of the optimum relative to it. -/
theorem neighbours (x : ℤ) (r : ℝ) (lo : 0 ≤ r) (hi : r ≤ 1) :
    r^2 ≤ ((x:ℝ)-r)^2 ∨ (1-r)^2 ≤ ((x:ℝ)-r)^2 := by
  by_cases h : x ≤ 0
  · have hx : (x:ℝ) ≤ 0 := by exact_mod_cast h
    left
    nlinarith [mul_nonneg (neg_nonneg.mpr hx) lo,sq_nonneg (x:ℝ)]
  · have hz : 1 ≤ x := Int.add_one_le_of_lt (lt_of_not_ge h)
    have hx : 1 ≤ (x:ℝ) := by exact_mod_cast hz
    right
    nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hi),
               sq_nonneg ((x:ℝ)-1)]

/-- Two separately identified rest contributions at equal six plus
three inventory. The remaining interaction difference can reverse
the measured ordering, even when every constituent contribution
is positive. -/
theorem missing (n p c w xn xp : ℝ) :
    6*c + 3*w + n + xn > 6*c + 3*w + p + xp ↔ xp-xn < n-p := by
  constructor <;> intro h <;> linarith

assert_no_sorry decomposition
assert_no_sorry neighbours
assert_no_sorry missing
end ReciprocalSeam.CutWork
