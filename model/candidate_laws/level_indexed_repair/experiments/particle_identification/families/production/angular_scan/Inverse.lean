import Mathlib.Tactic

/-! Algebra of the three-species angular scan. Physical rate normalization and
the common Born-current sector at the two energies are premises of the use. -/

namespace OPH.LevelIndexedRepair.AngularScan

def pair (x y z : ℝ) := x*y + x*z + y*z
noncomputable def moment (x y z : ℝ) := ((x+y+z)^3 - (x^3+y^3+z^3))/3

theorem triple (x y z : ℝ) :
    x*y*z = (x+y+z)*pair x y z - moment x y z := by
  unfold pair moment
  ring

theorem squared_pair (x y z : ℝ) :
    pair (x^2) (y^2) (z^2) =
      (pair x y z)^2 - 2*(x+y+z)^2*pair x y z +
      2*(x+y+z)*moment x y z := by
  unfold pair moment
  ring

theorem transform_square (a r x y z : ℝ) :
    pair (a+r*x^2) (a+r*y^2) (a+r*z^2) =
      3*a^2 + 2*a*r*((x+y+z)^2-2*pair x y z) +
      r^2 * pair (x^2) (y^2) (z^2) := by
  unfold pair
  ring

theorem upper_pair (a r x y z u v w : ℝ)
    (hx : u^2 = a+r*x^2) (hy : v^2 = a+r*y^2) (hz : w^2 = a+r*z^2) :
    2*(pair u v w - r*pair x y z) = (u+v+w)^2-3*a-r*(x+y+z)^2 := by
  unfold pair
  linear_combination -hx-hy-hz

theorem pair_lower (a r x y u v : ℝ) (ha : 0<a) (hr : 0<r)
    (hx0 : 0≤x) (hy0 : 0≤y) (hu : 0≤u) (hv : 0≤v)
    (hx : u^2 = a+r*x^2) (hy : v^2 = a+r*y^2) :
    a+r*x*y ≤ u*v := by
  have eq : (u*v)^2 - (a+r*x*y)^2 = a*r*(x-y)^2 := by
    rw [mul_pow, hx, hy]
    ring
  by_contra! bad
  have prodneg := mul_neg_of_neg_of_pos (sub_neg.mpr bad)
    (show 0 < u*v+(a+r*x*y) by positivity)
  nlinarith only [eq, prodneg, mul_nonneg (mul_nonneg ha.le hr.le) (sq_nonneg (x-y))]

theorem forward_gap (a r x y z u v w : ℝ)
    (hx : u^2 = a+r*x^2) (hy : v^2 = a+r*y^2) (hz : w^2 = a+r*z^2)
    (hxy : a+r*x*y ≤ u*v) (hxz : a+r*x*z ≤ u*w) (hyz : a+r*y*z ≤ v*w) :
    9*a ≤ (u+v+w)^2-r*(x+y+z)^2 := by nlinarith only [hx, hy, hz, hxy, hxz, hyz]

theorem linear_reduction (r a f g c e p q : ℝ)
    (hc : 2*c = g^2-3*a-r*f^2)
    (h : (c+r*e)^2-2*g^2*(c+r*e)+2*g*q =
      3*a^2+2*a*r*(f^2-2*e)+r^2*(e^2-2*f^2*e+2*f*p)) :
    r*(a+r*f^2-g^2)*e =
      -(c^2-2*g^2*c+2*g*q-3*a^2-2*a*r*f^2-2*r^2*f*p) := by
  linear_combination h-r*e*hc

theorem coefficient_negative (a r f g : ℝ) (ha : 0<a) (hr : 0<r)
    (gap : 9*a ≤ g^2-r*f^2) : r*(a+r*f^2-g^2) ≤ -8*a*r ∧ -8*a*r < 0 := by
  constructor
  · nlinarith only [mul_nonneg hr.le (sub_nonneg.mpr gap)]
  · nlinarith only [mul_pos ha hr]

end OPH.LevelIndexedRepair.AngularScan
