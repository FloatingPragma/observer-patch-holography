import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.PaidReturn

/-- The windows have widths a*w and b*w in a common comparison.
The same two observers can choose independent positive units and origins. -/
theorem window {a b w d : ℝ} (ha : 0 < a) (hb : 0 < b)
    (forward : 1920*a ≤ d + (1951+w)*b)
    (early : d + 1950*b ≤ (1918+w)*a)
    (late : d + 1965*b ≤ (1934+w)*a) : 14/31 ≤ w := by
  apply le_of_mul_le_mul_left _ (add_pos ha hb)
  linarith only [forward, early, late]

/-- If all three payments are assigned one instant each by both observers,
the two outward payments at the ends also impose reverse inequalities. -/
theorem identified {a b w d : ℝ} (ha : 0 < a) (hb : 0 < b)
    (forward : 1920*a ≤ d + (1951+w)*b)
    (early : d + 1946*b ≤ (1911+w)*a)
    (late : d + 1966*b ≤ (1935+w)*a) : 15/11 ≤ w := by
  apply le_of_mul_le_mul_left _ (add_pos ha hb)
  linarith only [forward, early, late]

end OPH.PaidReturn
