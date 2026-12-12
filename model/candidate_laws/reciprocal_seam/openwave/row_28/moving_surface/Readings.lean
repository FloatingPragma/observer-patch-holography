import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.MovingSurface.Readings

/-- Linearized responses y for three launches, s for the two adjacent epochs.
    A single scalar multiplying both postprocessed fields annihilates the wedge. -/
theorem test {a b c d e f p q r x y z k : ℝ}
    (one : d*p + e*q + f*r = k*(a*p + b*q + c*r))
    (two : d*x + e*y + f*z = k*(a*x + b*y + c*z)) :
    (b*f-c*e)*(q*z-r*y)+(c*d-a*f)*(r*x-p*z)+(a*e-b*d)*(p*y-q*x) = 0 := by
  linear_combination (a*p+b*q+c*r)*two - (a*x+b*y+c*z)*one

/-- Three independent rows annihilate no nonzero column. Reorder columns
    cyclically to read off all three components. -/
theorem exclude {a b c d e f g h i x y z : ℝ}
    (one : a*x + b*y + c*z = 0)
    (two : d*x + e*y + f*z = 0)
    (three : g*x + h*y + i*z = 0)
    (rank : a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g) ≠ 0) : x = 0 := by
  apply (mul_eq_zero.mp ?_).resolve_left rank
  linear_combination (e*i-f*h)*one+(c*h-b*i)*two+(b*f-c*e)*three

/-- At a first response to the leading coefficient all lower powers vanish. -/
theorem front {before now next a b c x y z q : ℝ}
    (law : next + before = q*now)
    (dark : now = 0) (past : before = 0)
    (signal : next = a*x+b*y+c*z) : a*x+b*y+c*z = 0 := by
  rw [dark,past] at law
  linarith only [signal,law]

assert_no_sorry test
assert_no_sorry exclude
assert_no_sorry front
end ReciprocalSeam.MovingSurface.Readings
