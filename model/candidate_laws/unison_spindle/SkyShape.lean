import Std

/-! Finite algebra of the paired distance test. The secant argument
    and the Gaussian coverage calculation are separate in SKY_SHAPE.md. -/
namespace Spindle.SkyShape

variable {K : Type} [Lean.Grind.CommRing K]

/-- Twice the signed gap times the positive bin spacing. -/
def gap (a b x y m : K) := 2*(b-a)*(a*x-m) + a^2*(x-y)

/-- The extrapolation of the line through (a,x) and (b,y)
    has intercept r. Compare its trapezoid area to m. -/
theorem trapezoid (a b x y m r : K) (hr : (b-a)*r = b*x-a*y) :
    gap a b x y m = (b-a)*(a*(r+x)-2*m) := by
  unfold gap
  grind

/-- Adding k u²/2 to the radial reading and its integral to m
    removes k a² (3b-a)/12 from the unscaled contrast. -/
theorem correction (a b x y m k : K) :
    gap a b (6*x+3*k*a^2) (6*y+3*k*b^2) (6*m+k*a^3) =
    6*gap a b x y m - (b-a)*k*a^2*(3*b-a) := by
  unfold gap
  grind

/-- The linear plus quadratic count clock has positive second derivative
    after factoring out its positive response and clearing four. -/
theorem mixed (r : K) :
    (2-r)^2 - 2*r*(1-r) = 1 + 3*(1-r)^2 := by grind

/-- A common relative allowance e on each term. The adverse shifts
    in the two negative terms have the opposite sign. -/
theorem allowance (p q m x y z e : Rat)
    (hp : (1-e)*p ≤ x) (hq : y ≤ (1+e)*q) (hm : z ≤ (1+e)*m) :
    p-q-m-e*(p+q+m) ≤ x-y-z := by grind

end Spindle.SkyShape
