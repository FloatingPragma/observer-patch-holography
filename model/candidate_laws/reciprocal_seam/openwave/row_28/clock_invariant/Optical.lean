import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.OW28.Optical

/-- Varying the delay of the remote observer removes its unknown gain. -/
theorem compensate (flight home far first second : ℝ)
    (h : first = flight + home + far) (k : second = flight + home + 2 * far) :
    2 * first - second - home = flight := by linarith

/-- On the pitch of the tested station, an error of 0.97 per corrected
return leaves a strict squared excess. The gain is local to this station. -/
theorem local_contrast (g d a b : ℝ) (gain : 0 < g) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : g * d ≥ 8 - 97 / 100)
    (left : g * a ≤ 4 + 97 / 100) (right : g * b ≤ 4 + 97 / 100) :
    a ^ 2 + b ^ 2 < d ^ 2 := by
  have h₁ : (8 - 97/100:ℝ)^2 ≤ (g*d)^2 :=
    pow_le_pow_left₀ (by norm_num) hd 2
  have h₂ := pow_le_pow_left₀ (mul_nonneg gain.le ha) left 2
  have h₃ := pow_le_pow_left₀ (mul_nonneg gain.le hb) right 2
  apply lt_of_mul_lt_mul_left _ (sq_nonneg g)
  nlinarith only [h₁, h₂, h₃]

/-- The midpoint bounds are obtained from optical geodesics in the text.
a,b,c,d are cyclic sides. x,y are diagonals. e,f are distances from
the midpoint of x to the remaining stations. -/
theorem optical_bound (a b c d x y e f : ℝ)
    (left : 4 * e^2 + x^2 ≤ 2 * (a^2 + b^2))
    (right : 4 * f^2 + x^2 ≤ 2 * (c^2 + d^2))
    (tri : y ≤ e + f) (hy : 0 ≤ y) :
    x^2 + y^2 ≤ a^2 + b^2 + c^2 + d^2 := by
  nlinarith only [left, right, pow_le_pow_left₀ hy tri 2, sq_nonneg (e-f)]

/-- Four strictly positive local contrasts exclude the joint patch. -/
theorem incompatible (a b c d x y : ℝ)
    (first : a^2 + d^2 < x^2) (second : a^2 + b^2 < y^2)
    (third : b^2 + c^2 < x^2) (fourth : c^2 + d^2 < y^2)
    (metric : x^2 + y^2 ≤ a^2 + b^2 + c^2 + d^2) : False := by
  linarith

end ReciprocalSeam.OW28.Optical
