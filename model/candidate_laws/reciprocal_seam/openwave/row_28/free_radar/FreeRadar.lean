import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace OPH.Observers.FreeRadar

/-- The coordinate geodesic equation in observer radar coordinates (c=1).
Taking Y=sinh(h*x)/h, its chain-rule second derivative is h*S*v²+C*x''.
Here S=sinh(h*x) and C=cosh(h*x). -/
theorem transformed_acceleration (h S C v acc : ℝ) (hc : C ≠ 0)
    (geo : acc = h * (S/C) * (1-v^2)) :
    h*S*v^2 + C*acc = h*S := by
  rw [geo]
  field_simp
  ring

/-- Three equally spaced samples of any combination of growing and
decaying solutions satisfy the same recurrence, for arbitrary initial data. -/
theorem three_samples (a b q : ℝ) (hq : q ≠ 0) :
    a*q^2 + b/q^2 = (q+1/q)*(a*q+b/q)-(a+b) := by
  field_simp
  ring

/-- If a radial geodesic responds to two tagged calibration pulses, its
slope in the exponential timestamp relation is determined. -/
theorem determine_slope (a b z₁ w₁ z₂ w₂ : ℝ)
    (first : w₁-z₁ = a*(z₁*w₁)+b) (second : w₂-z₂ = a*(z₂*w₂)+b)
    (different : z₂*w₂-z₁*w₁ ≠ 0) :
    a = ((w₂-z₂)-(w₁-z₁))/(z₂*w₂-z₁*w₁) := by
  apply (eq_div_iff different).2
  linarith only [first, second, mul_sub a (z₂*w₂) (z₁*w₁)]

/-- Once the two trajectory constants and the next launch are given, the
previously hidden return is fixed. -/
theorem held_return (a b z w : ℝ) (receipt : w-z = a*(z*w)+b)
    (window : 1-a*z ≠ 0) : w=(z+b)/(1-a*z) := by
  apply (eq_div_iff window).2
  linear_combination receipt

end OPH.Observers.FreeRadar
