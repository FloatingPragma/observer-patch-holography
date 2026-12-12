import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace SourceClocks

/-- Clock gains have already been corrected. p is the pole at the home
station, t at the second station, and r the second radius in home units. -/
theorem radii (p t r a b d : ℝ)
    (h0 : r*a*p = t) (h1 : r*b*(p-1) = t-1) (h2 : r*d*(p-2) = t-2) :
    r*(p*(d-2*b+a)-2*(d-b)) = 0 ∧ r*(p*a-(p-1)*b)=1 := by
  constructor <;> linarith

/-- A nonconstant response at a positive radius gives the unique pole. -/
theorem pole (p t r a b d : ℝ) (hr : r ≠ 0)
    (h0 : r*a*p=t) (h1 : r*b*(p-1)=t-1) (h2 : r*d*(p-2)=t-2)
    (neq : a ≠ b) : d-2*b+a ≠ 0 ∧ p*(d-2*b+a) = 2*(d-b) := by
  have z := sub_eq_zero.mp ((mul_eq_zero.mp (radii p t r a b d h0 h1 h2).1).resolve_left hr)
  exact ⟨fun eq => by rw [eq] at z; exact neq (by linarith), z⟩

/-- Normalized mass step k and vacuum curvature l from the two slopes. -/
theorem slopes (u v a b k l : ℝ) (hu : k*u=1-l*a) (hv : k*v=1-l*b) :
    k*(b*u-a*v)=b-a ∧ l*(b*u-a*v)=u-v := by
  constructor
  · linear_combination b*hu - a*hv
  · linear_combination u*hv - v*hu

/-- The stationary radial echo sets the dimensional scale. -/
theorem scale (l f integral duration rate radius : ℝ)
    (clock : duration^2=radius^2*f*integral^2)
    (curvature : l=rate*radius^2) :
    rate*duration^2=l*f*integral^2 := by
  rw [clock, curvature]
  ring

/-- In the central station's radar units the log inverse lapse satisfies
w''=(λ+2μ/r³) exp(-2w) on the spherical radial ray. -/
theorem derivative (wpp f f₀ fpp m r l : ℝ)
    (metric : -fpp*r^3=4*m+2*l*r^3)
    (chain : 2*f₀*wpp= -f*fpp) :
    f₀*wpp*r^3 = f*(l*r^3+2*m) := by
  linear_combination f/2*metric + r^3/2*chain

/-- The secant inequality for the convex residual
w(x)-k x²/2 at -a,0,b. -/
theorem bracket (a b x y k : ℝ)
    (secant : 0 ≤ b*(x-k*a^2/2)+a*(y-k*b^2/2)) :
    k*a*b*(a+b) ≤ 2*(b*x+a*y) := by
  linarith

/-- Stronger secant inequality when the first segment is on the
smaller-radius side and sees at least h additional curvature. -/
theorem source (a b x y k h : ℝ)
    (secant : 0 ≤ b*(x-(k+h)*a^2/2)+a*(y-k*b^2/2)) :
    a*b*(k*(a+b)+h*a) ≤ 2*(b*x+a*y) := by
  linarith

assert_no_sorry source
assert_no_sorry radii
assert_no_sorry pole
assert_no_sorry slopes
assert_no_sorry scale
assert_no_sorry derivative
assert_no_sorry bracket

end SourceClocks
