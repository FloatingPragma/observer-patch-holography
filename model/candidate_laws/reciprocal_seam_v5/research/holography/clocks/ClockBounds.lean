import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV5.ClockBounds

/-- If both clock comparisons are correct, arbitrary fixed local gains cancel. -/
theorem gains {a b s t x y : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hs : 0 < s) (ht : 0 < t)
    (h : a * s < b * x) (k : b * t < a * y) : s * t < x * y := by
  have p := mul_lt_mul h k.le (mul_pos hb ht) (lt_trans (mul_pos ha hs) h).le
  apply lt_of_mul_lt_mul_left _ (mul_pos ha hb).le
  linarith only [p]

/-- A convex return below two measured upper brackets lies below this held date. -/
theorem chord {x y u v p f g h : ℝ} (hx : 0 < x) (hy : x < y)
    (h0 : f ≤ u) (h1 : h ≤ v)
    (hc : y * g ≤ (y - x) * f + x * h)
    (hp : (p - u) * y > (v - u) * x) : g < p := by
  have a := mul_le_mul_of_nonneg_left h0 (sub_nonneg.mpr hy.le)
  have b := mul_le_mul_of_nonneg_left h1 hx.le
  apply lt_of_mul_lt_mul_left _ (lt_trans hx hy).le
  linarith only [a,b,hc,hp]

/-- Optical dates. Every intermediate record forces a causal comparison. -/
theorem intermediate (start finish remote radius : ℝ)
    (h : 2 * radius < finish - start) :
    radius ≤ remote - start ∨ radius ≤ finish - remote := by
  by_cases p : radius ≤ remote - start
  · exact Or.inl p
  · exact Or.inr (by linarith)

/-- Invariance of the negative acceleration test under a 7/5 duration spread. -/
theorem distortion (a b : ℝ)
    (ha : 7 * 2460461 * a ≥ 5 * 13447259)
    (hb : 5 * 1952779 * b ≤ 7 * 5097326) : b < a := by
  linarith

/-- One common multiplier with a relative error bounds each volume ratio. -/
theorem relative {eps gain v w s t : ℝ} (hs : 0 < s) (ht : 0 < t)
    (he : 0 ≤ eps) (he' : eps ≤ 1)
    (h : (1-eps)*gain*s ≤ v) (k : w ≤ (1+eps)*gain*t) :
    (1-eps)*w*s ≤ (1+eps)*v*t := by
  have a := mul_le_mul_of_nonneg_left k (mul_nonneg (sub_nonneg.mpr he') hs.le)
  have b := mul_le_mul_of_nonneg_left h (mul_nonneg (show 0 ≤ 1 + eps by linarith) ht.le)
  linarith only [a,b]

assert_no_sorry gains
assert_no_sorry chord
assert_no_sorry intermediate
assert_no_sorry distortion
assert_no_sorry relative

end ReciprocalSeamV5.ClockBounds
