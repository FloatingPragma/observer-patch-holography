import Std

/-! Local terminal signs. This verifies the arithmetic of the conditional
    test for rational probabilities. A reader must separately establish
    the interval containing each conditional plus probability. -/
namespace Spindle.Registration

/-- Clamping the prediction to the interval puts every possible
    truth on the opposite side of the denominator. -/
theorem projection (a b p m q : Rat) (h : a ≤ m) (k : m ≤ b)
    (clip : q = max a (min b p)) :
    (m - q) * (p - q) ≤ 0 := by
  by_cases lo : p ≤ a
  · have eq : q = a := by grind
    have H := Rat.mul_le_mul_of_nonneg_left (show p - q ≤ 0 by grind)
      (show 0 ≤ m - q by grind)
    grind
  by_cases hi : b ≤ p
  · have eq : q = b := by grind
    have H := Rat.mul_le_mul_of_nonneg_right (show m - q ≤ 0 by grind)
      (show 0 ≤ p - q by grind)
    grind
  have eq : q = p := by grind
  rw [eq]
  grind

/-- r and s are the two likelihood ratios for a plus and a minus. -/
theorem one (p m q r s : Rat) (lo : 0 < q) (hi : q < 1)
    (plus : q * r = p) (minus : (1 - q) * s = 1 - p)
    (proj : (m - q) * (p - q) ≤ 0) :
    m * r + (1 - m) * s ≤ 1 := by
  have h := Rat.mul_pos lo (show 0 < 1 - q by grind)
  apply Rat.le_of_mul_le_mul_left _ h
  have u : m * (1 - q) * (q * r) = m * (1 - q) * p := by rw [plus]
  have v : (1 - m) * q * ((1 - q) * s) = (1 - m) * q * (1 - p) := by rw [minus]
  grind

/-- Each conditional expected factor can only decrease a nonnegative capital. -/
theorem step (m r s z : Rat) (h : m * r + (1 - m) * s ≤ 1) (hz : 0 ≤ z) :
    m * (z * r) + (1 - m) * (z * s) ≤ z := by
  have k := Rat.mul_le_mul_of_nonneg_left h hz
  grind

end Spindle.Registration
