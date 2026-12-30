import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ForkClockMarks

/-- A change of projective date multiplies each difference by the
same determinant and by one factor for each of its endpoints. -/
theorem dateDifference (a b c d x y : ℝ) (hx : c + d*x ≠ 0) (hy : c + d*y ≠ 0) :
    (a+b*y)/(c+d*y) - (a+b*x)/(c+d*x) =
      (b*c-a*d)*(y-x)/((c+d*y)*(c+d*x)) := by
  rw [div_sub_div _ _ hy hx]
  congr 1
  ring

/-- The gate's inner credit position is fixed up to this one-sided bound
by three uniform received motor marks and a single interval clock. -/
theorem innerGate (z x : ℝ) (hz : 0 < z) (hx : 0 < x)
    (h : (2-x)/x = (z+1)^2/z) : 3/5 ≤ 1-x := by
  have hs : 4 ≤ (z+1)^2/z := by
    apply (le_div_iff₀ hz).2
    nlinarith [sq_nonneg (z-1)]
  rw [← h] at hs
  have hi := (le_div_iff₀ hx).1 hs
  linarith

/-- Four successive uniform motor marks have ratio four. The geometric
progression at either enrolled index has strictly greater ratio. -/
theorem heldMarks (z : ℝ) (hz : 0 < z) :
    9 ≤ (z^2+z+1)^2/z^2 ∧
    6 ≤ (z^2+z+1)*(z^2+1)/z^2 := by
  have hd : 0 < z^2 := by positivity
  constructor
  · apply (le_div_iff₀ hd).2
    have hp : 0 ≤ (z-1)^2*(z^2+4*z+1) := by positivity
    nlinarith only [hp]
  · apply (le_div_iff₀ hd).2
    have hp : 0 ≤ (z-1)^2*(z^2+3*z+1) := by positivity
    nlinarith only [hp]

assert_no_sorry dateDifference
assert_no_sorry innerGate
assert_no_sorry heldMarks

end ForkClockMarks
