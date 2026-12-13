import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.CommonSource

/-- Conditioning on the three known symmetry spaces. No purity assumption. -/
theorem certify (e o u r eps : ℝ) (uniform : 0 ≤ u)
    (sum : e+o+u=1) (reading : 9*r = -e+o+2*u)
    (err : r ≤ -1/9+eps) : 1-9*eps/2 ≤ e := by
  linarith

theorem charge (e o r q : ℝ) (plane : e+o=1)
    (reading : 9*r = -e+o) (centre : 3*q=2*e-1) : q = -3*r := by
  linarith

/-- A classical mixture of routing choices for two strict pairs. -/
theorem routing (a b c q : ℝ) (sum : a+b+c=1)
    (centre : q = (a+c)/2 - 1/3) : 0 < q ↔ b < 1/3 := by
  constructor <;> intro <;> linarith

/-- Transfers leave orthogonal gap records on the three initial intervals.
    Each outward comparison has the same lower bound. -/
theorem escape (l c r dl dc dr m survive : ℝ) (total : l+c+r=1)
    (left : m*l ≤ dl) (middle : m*c ≤ dc) (right : m*r ≤ dr)
    (gap : survive+dl+dc+dr ≤ 1) : survive ≤ 1-m := by
  have h : m*l+m*c+m*r=m := by rw [← mul_add, ← mul_add, total, mul_one]
  linarith

/-- The measurements at the two field settings remove a common offset.
    The first reading uses one matched minority distribution in both classes. -/
theorem difference (x y z d f a : ℝ) (total : x+y+z=1)
    (zero : 108*d = x+19*y+55*z+a)
    (minus : 108*f = 7*x-11*y-11*z+a) :
    108*(d-f)=30+36*(z-x) := by
  linarith

/-- A vacancy after triple one saves the price of one exchange on layer one. -/
theorem gap (g f d : ℝ) (large : 4/108 < g)
    (square : f ≤ 4) (price : d=f/108-g) : d < 0 := by
  linarith

end ReciprocalSeam.CommonSource
