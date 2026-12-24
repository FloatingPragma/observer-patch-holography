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

/-- Upper area over the outer interval, corrected by the same quadratic
    that gives the inner lower bound in correction. Multiply by twelve. -/
theorem outer (a b x y k : K) :
    3*(b-a)*(2*x+k*a^2 + (2*y+k*b^2)) - 2*k*(b^3-a^3) =
    6*(b-a)*(x+y) + k*(b-a)^3 := by grind

/-- Cancel the unknown excess of path length over transverse distance.
    A and J are the inner and outer contrasts. E and F are the allowances
    for the same lower bound on the second derivative of the radial rate. -/
theorem eliminate (A J E F ga gb k : Rat)
    (hk : 0 ≤ k) (hin : A ≤ ga+E) (hout : J ≤ ga-gb+F)
    (hg : (1+k)*ga ≤ gb) :
    k*A+J ≤ k*E+F := by
  have := Rat.mul_le_mul_of_nonneg_left hin hk
  grind

/-- Suppose the scaled volume bound holds for every floor up
    to the smaller of the near minimum and the far transverse
    reading. Eliminate that unknown minimum from the two
    differences. The inputs are in the same acoustic units. -/
theorem turnover (near far mid width cap gap : Rat) (h : 0 < gap)
    (bound : ∀ t : Rat, t ≤ near → t ≤ width → t ≤ cap)
    (left : cap + gap ≤ mid) (radius : cap + gap ≤ width)
    (right : far + gap ≤ mid) :
    near + gap ≤ mid ∧ far + gap ≤ mid := by
  have below : near ≤ width := by
    by_cases small : near ≤ width
    · exact small
    have := bound width (by grind) (by grind)
    grind
  have := bound near (by grind) below
  grind

end Spindle.SkyShape
