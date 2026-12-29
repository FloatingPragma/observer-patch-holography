import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.ScreenPair

/-- A split state has coordinates (0,x,y,0) in the measured two-port basis.
    On both factors the first row of the second analyzer is (a,b). -/
theorem split_in_two_bases (a b x y : ℂ) (hab : a*b ≠ 0)
    (dark : a*b*x + b*a*y = 0) : y = -x := by
  have h : a*b*(x+y) = 0 := by linear_combination dark
  have hs := (mul_eq_zero.mp h).resolve_left hab
  linear_combination hs

/-- Both factors undergo the common linear transformation [[a,b],[c,d]].
    The four displayed expressions are its action on (0,x,-x,0). -/
theorem pair_on_one_lap (a b c d x : ℂ) :
    a*b*x + b*a*(-x) = 0 ∧
    a*d*x + b*c*(-x) = (a*d-b*c)*x ∧
    c*b*x + d*a*(-x) = -(a*d-b*c)*x ∧
    c*d*x + d*c*(-x) = 0 := by
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

end OPH.ScreenPair
