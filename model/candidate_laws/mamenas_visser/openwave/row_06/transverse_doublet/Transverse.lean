import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.Transverse

/-- The two axial-projector probabilities exhaust a normalized transverse input. -/
theorem crossed_zero (px py : ℝ) (h : px + py = 1) : 1/2 ≤ px ∨ 1/2 ≤ py := by
  by_cases hx : 1/2 ≤ px
  · exact Or.inl hx
  · right; linarith

/-- The signed orbital bins can give a half mean while a third outcome remains. -/
theorem circular_mean (c : ℝ) :
    ((1+c)/2)^2 - ((1-c)/2)^2 = c ∧
    ((1+c)/2)^2 + (1-c^2)/2 + ((1-c)/2)^2 = 1 := by
  constructor <;> ring

/-- A real two-by-two leakage matrix bounds every real quadrature.
Apply twice to cover a complex input, using the norm of its two quadratures. -/
theorem quadratic_floor (a b d t x y : ℝ) (ha : 0 < a-t)
    (hdet : 0 ≤ (a-t)*(d-t)-b^2) :
    t*(x^2+y^2) ≤ a*x^2 + 2*b*x*y + d*y^2 := by
  have hid : (a-t)*((a*x^2 + 2*b*x*y + d*y^2)-t*(x^2+y^2)) =
      ((a-t)*x + b*y)^2 + ((a-t)*(d-t)-b^2)*y^2 := by ring
  have hnon := add_nonneg (sq_nonneg ((a-t)*x + b*y)) (mul_nonneg hdet (sq_nonneg y))
  rw [← hid] at hnon
  have h := nonneg_of_mul_nonneg_right hnon ha
  linarith

end OPH.MamenasVisser.Transverse
