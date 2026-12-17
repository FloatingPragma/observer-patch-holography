import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite moment identities for a translated family. The spherical addition
law and common compact source are hypotheses of this check. -/
namespace V5Common.Stress

theorem translated {a b z c m n e s l r : ℝ}
    (base : s = a * (m - b * e))
    (left : l = a * (c * m + z * n - b * e))
    (right : r = a * (c * m - z * n - b * e)) :
    s - (l + r) / 2 = (1 - c) * (s + a * b * e) := by
  rw [base, left, right]
  ring

theorem positive_deficit {a b c e s l r : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : c < 1) (he : 0 ≤ e) (hs : 0 < s)
    (delta : s - (l + r) / 2 = (1 - c) * (s + a * b * e)) :
    (l+r)/2 < s := by
  have hp := mul_pos (sub_pos.mpr hc)
    (add_pos_of_pos_of_nonneg hs (mul_nonneg (mul_pos ha hb).le he))
  linarith

theorem flat {a t w m e s l r : ℝ}
    (base : s = a * m)
    (left : l = a * (m + w - t * e))
    (right : r = a * (m - w - t * e)) :
    s - (l + r)/2 = a*t*e := by
  rw [base, left, right]
  ring

/-- Normalize all three measurements by the common positive register slope. -/
theorem minimum_error {s l r err : ℝ}
    (gap : s/16 ≤ s - (l+r)/2)
    (hm : s ≤ 1+err) (hl : 1-err ≤ l) (hr : 1-err ≤ r) :
    1/31 ≤ err := by
  linarith

/-- Sum the three opposite boosts of speed one half. -/
theorem traceless_boosts {t a b c f g h : ℝ} (trace : a+b+c=t) :
    ((4*t+4*f+a)/3 + (4*t-4*f+a)/3 + (4*t+4*g+b)/3 +
     (4*t-4*g+b)/3 + (4*t+4*h+c)/3 + (4*t-4*h+c)/3) / 6 =
     (13/9) * t := by
  linarith

end V5Common.Stress
