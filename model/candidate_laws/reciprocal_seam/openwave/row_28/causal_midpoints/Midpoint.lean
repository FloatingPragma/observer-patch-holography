import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra of geodesic midpoints and three surrounding writers.
The cone and proper-time interpretation is an input. -/

namespace ReciprocalSeam.CausalMidpoints

/-- The norm of b Y − a X is nonpositive, with a and b the positive
hyperbolic cosines of the two half-spacings. -/
theorem causal_midpoint (a b xy : ℝ) (ha : 0 < a) (hb : 0 < b)
    (causal : a^2+b^2-2*a*b*xy ≤ 0) : 1 ≤ xy := by
  by_contra! h
  have hpos := mul_pos (mul_pos ha hb) (sub_pos.mpr h)
  nlinarith [sq_nonneg (a-b)]

/-- Eliminate v directly with the two outer inequalities. -/
theorem eliminate (a b t v w : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (first : v*a-t*b ≤ w) (second : -w ≤ v*b-t*a) :
    (a+b)*((a-b)*t) ≤ (a+b)*w := by
  linarith [mul_le_mul_of_nonneg_left first hb,
    mul_le_mul_of_nonneg_left second ha]

/-- Identity for each component of the projected spatial vectors. -/
theorem three_leaves (x y z : ℝ) :
    (x-y)^2+(y-z)^2+(z-x)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x+y+z)]

/-- At most one of the two endpoint squared radii is needed. -/
theorem envelope (mix c d r : ℝ) (lo : 0 ≤ mix) (hi : mix ≤ 1)
    (h : r ≤ (1-mix)*c+mix*d) : r ≤ max c d := by
  have h₁ := mul_le_mul_of_nonneg_left (le_max_left c d) (sub_nonneg.mpr hi)
  have h₂ := mul_le_mul_of_nonneg_left (le_max_right c d) lo
  linarith

/-- No common multiplicative count gain with a smaller tolerance. -/
theorem error_floor (b p q δ : ℝ)
    (low : p*q ≤ b) (hi : b*(1-δ) ≤ 76) (short : 17 ≤ p*(1+δ))
    (e : δ ≤ 1) (pos : 0 ≤ 1+δ) (hq : 0 ≤ q) :
    17*q-76 ≤ δ*(17*q+76) := by
  have h₁ := mul_le_mul_of_nonneg_right low (sub_nonneg.mpr e)
  have h₂ := mul_le_mul_of_nonneg_right (le_trans h₁ hi) pos
  have h₃ := mul_le_mul_of_nonneg_right short (mul_nonneg hq (sub_nonneg.mpr e))
  linarith

end ReciprocalSeam.CausalMidpoints
