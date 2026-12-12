import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ThreeEncounters
set_option autoImplicit false

/-- The ordered product of translations with coordinates
    (-c,0), (0,-d), (0,b), (a,0) adds these signed cross terms. -/
theorem phase (a b c d : ℝ) :
    - ((-c)*(-d) + (-c)*b - (b-d)*a) = (a+c)*(b-d) := by ring

/-- After the first two stock orders give no signed response, the outgoing
    write is minus the signed mean of the final exchanged probabilities.
    Here s and t are sine and cosine of the signed mark, x+i y is the sum
    over histories with an extra occupied second interval. -/
theorem write (base x y s t : ℝ) :
    ((base + 2*(t*x+s*y)) - (base + 2*(t*x-s*y)))/2=2*s*y := by ring

/-- Compare two arms with the same direct reception. -/
theorem returnSignal (direct gain s y z : ℝ) :
    (direct+gain*(2*s*y))-(direct+gain*(2*s*z))=gain*(2*s*(y-z)) := by ring

/-- A lag-two difference and no earlier difference suffice to fix the
    first two coefficients of the quotient after aligning the direct pulse. -/
theorem quotient (d a b r j q : ℝ) (h : d*q=r*j) :
    b+r*j=b+0*a+q*d := by rw [← h]; ring

assert_no_sorry phase
assert_no_sorry write
assert_no_sorry returnSignal
assert_no_sorry quotient
end ReciprocalSeam.ThreeEncounters
