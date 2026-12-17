import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailNature

/-- Convert the read clock and the vacuum transfer. T is the duration of
one short echo, sigma the increment per return, k the optical exponent
per modular unit, H the inverse vacuum time in the chosen physical unit. -/
theorem echo (T sigma k H age : ℝ)
    (cal : 2*(k*sigma) = H*T) (past : 5*T ≤ age) (h : 0 < H) :
    10*k*sigma ≤ H*age := by
  linarith [mul_le_mul_of_nonneg_left past h.le]

/-- For a convex range, the second positive fall divided by
its duration cannot exceed the first average fall. -/
theorem convexClock (d₁ d₂ a b lo hi c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (pos : 0 < hi) (fall : d₂*a ≤ d₁*b)
    (first : d₁ ≤ hi) (next : lo ≤ d₂) (gap : c*hi < lo) :
    c*a < b := by
  apply lt_of_mul_lt_mul_right _ pos.le
  linarith [mul_lt_mul_of_pos_right gap ha,
    mul_le_mul_of_nonneg_right first hb.le, mul_le_mul_of_nonneg_right next ha.le]

/-- A ceiling on one register predicts a smaller physical area only
after an independent bound on the part of the loss unrelated to area. -/
theorem smallerArea (s₀ s₁ q₀ q₁ cap d b a₀ a₁ scale : ℝ)
    (ref : cap ≤ s₀ + q₀ + d) (ceil : s₁ + q₁ ≤ cap)
    (factor : 0 < scale) (cal : q₀-q₁ ≤ scale*(a₀-a₁)+b)
    (size : b+d < s₁-s₀) : a₁ < a₀ := by
  by_contra! larger
  linarith [mul_nonpos_of_nonneg_of_nonpos factor.le (sub_nonpos.mpr larger)]

assert_no_sorry echo
assert_no_sorry convexClock
assert_no_sorry smallerArea

end ReciprocalSeamV4.RailNature
