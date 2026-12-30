import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.MarkedRadar

def outsideTime (launch seen reply caught : ℝ) := seen - launch + (caught - reply)

/-- The same three endpoint events and a strictly later departure at the
mirror imply a strictly shorter time outside it, on any common dating. -/
theorem later_reply (a b c c' d : ℝ) (later : c < c') :
    outsideTime a b c' d < outsideTime a b c d := by
  unfold outsideTime
  linarith only [later]

/-- The three equal spokes and fixed volume allow both equilateral bases.
L² is the squared spoke length. Omitting the common divisor 144 gives the
two sides of the squared-volume comparison. -/
theorem equal_positive_volume :
    (1 : ℝ)^4 * (3 * (427 / 656) - 1^2) =
      (5/4 : ℝ)^4 * (3 * (427 / 656) - (5/4)^2) ∧
    0 < 3 * (427/656 : ℝ) - (5/4)^2 := by
  norm_num

/-- Equilateral areas are one common factor times squared side length. -/
theorem outside_area_ratio (unit : ℝ) :
    unit * (5/4 : ℝ)^2 = (25/16 : ℝ) * (unit * (1 : ℝ)^2) := by
  ring

assert_no_sorry later_reply
assert_no_sorry equal_positive_volume
assert_no_sorry outside_area_ratio
end OPH.MarkedRadar
