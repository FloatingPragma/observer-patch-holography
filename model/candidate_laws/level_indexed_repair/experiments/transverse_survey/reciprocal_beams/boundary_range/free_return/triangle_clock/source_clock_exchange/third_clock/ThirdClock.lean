import Mathlib.Tactic

namespace OPH.ThirdClock

private theorem four_amgm (p q r s : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hr : 0 ≤ r) (hs : 0 ≤ s) :
    256 * p*q*r*s ≤ (p+q+r+s)^4 := by
  have l : 4*p*q ≤ (p+q)^2 := by nlinarith [sq_nonneg (p-q)]
  have h : 4*r*s ≤ (r+s)^2 := by nlinarith [sq_nonneg (r-s)]
  have prod := mul_le_mul l h (by positivity) (by positivity)
  have m : 4*(p+q)*(r+s) ≤ (p+q+r+s)^2 := by
    nlinarith [sq_nonneg ((p+q)-(r+s))]
  have upper := pow_le_pow_left₀ (show 0 ≤ 4*(p+q)*(r+s) by positivity) m 2
  nlinarith only [prod, upper]

/-- A weighted itinerary with a, b and d traversals. Rational split t can be
chosen separately on each certified chain without assigning the triangle's shape. -/
theorem itinerary_cap (a b d x y z t : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (ht : 0 ≤ t) (h₁ : 0 ≤ b+d-t) (h₂ : 0 ≤ a+d-t) (h₃ : 0 ≤ a+b-t) :
    256*t*(b+d-t)*(a+d-t)*(a+b-t)*((x+y+z)*x*y*z)
      ≤ (a*(y+z)+b*(x+z)+d*(x+y))^4 := by
  have h := four_amgm (t*(x+y+z)) ((b+d-t)*x) ((a+d-t)*y) ((a+b-t)*z)
    (by positivity) (mul_nonneg h₁ hx) (mul_nonneg h₂ hy) (mul_nonneg h₃ hz)
  convert h using 1 <;> ring

/-- Let x,y,z be the semiperimeter minus each corresponding side and let
A² = (x+y+z)xyz by Heron's formula. On the witnessed 5,3,7 itinerary,
the fourth power of the internal path length bounds the squared area. -/
theorem weighted_face_cap (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    256 * (612864 / 625 : ℝ) * ((x+y+z)*x*y*z)
       ≤ (5*(y+z)+3*(x+z)+7*(x+y))^4 := by
  have h := four_amgm ((12/5)*(x+y+z)) ((38/5)*x) ((48/5)*y) ((28/5)*z)
    (by positivity) (by positivity) (by positivity) (by positivity)
  linarith only [h]

/-- The same source interreceipt duration is bracketed by the dated
intervals of the two other receivers. Only a prior physical conversion
of their dated intervals would give a bound in proper time. -/
theorem nested_intervals (l a b u : ℝ) (h1 : l < a) (h2 : b < u) :
    b-a < u-l := by linarith

end OPH.ThirdClock
