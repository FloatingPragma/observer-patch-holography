import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false
namespace ReciprocalSeam.Intact

/-- Each compatible unordered exchange supplies at most the sum
of the two word weights across its two directions. -/
theorem edge (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

/-- Use degree at most five off the opening and eight on the opening. -/
theorem moved (s p d : ℝ) (bound : s ≤ 8 * (1-p) + 5*p)
    (report : 8-d ≤ s) : p ≤ d/3 := by linarith

/-- In a selected block at least (3-d)/3 of the squared norm lies
in the uniform component. The projections onto permitted and missing
labels give a lower bound on the missing norm. Here u,v are the
lengths of a normalized uniform direction on permitted and missing
labels, x,y the lengths of the report there. -/
theorem outside (u v x y r e : ℝ)
    (unit : u^2+v^2=1) (mass : x^2+y^2 ≤ 1)
    (ordinate : 0 ≤ v) (abscissa : 0 ≤ u)
    (overlap : r ≤ u*x+v*y) (positive : 0 ≤ r)
    (gap : r^2+e^2=1) (err : 0 ≤ e) :
    v*r-u*e ≤ y := by
  have h : (v*x-u*y)^2 + (u*x+v*y)^2 ≤ 1 := by
    have a := congrArg (fun b : ℝ => b * (x^2+y^2)) unit
    dsimp at a
    nlinarith
  have b : v*x-u*y ≤ e := by
    nlinarith [mul_nonneg (sub_nonneg.mpr overlap)
      (show 0 ≤ u*x+v*y+r by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left overlap ordinate,
    mul_le_mul_of_nonneg_left b abscissa,
    congrArg (fun b : ℝ => b*y) unit]

assert_no_sorry edge
assert_no_sorry moved
assert_no_sorry outside
end ReciprocalSeam.Intact
