import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.WickContact

variable {R : Type} [CommRing R]

/-- Two directed differences realize a scalar relative to a
three-face reference, up to the factor three. -/
theorem regional (x y z : R) :
    (x-y)+(x-z) = 3*x-(x+y+z) := by ring

/-- Two nonzero strengths give both independent transition coefficients. -/
theorem responses (h u v : R) :
    let d := fun t : R => -t^2*u+t^4*v
    d (2*h)-16*d h = 12*h^2*u ∧ d (2*h)-4*d h = 12*h^4*v := by
  dsimp
  constructor <;> ring

theorem determinant (h : R) :
    (-h^2)*(2*h)^4-h^4*(-(2*h)^2) = -12*h^6 := by ring

/-- Changing the background subtraction mixes the square back into
the fourth reading. -/
theorem subtraction (x a b : R) :
    (x^4-6*b*x^2+3*b^2)-(x^4-6*a*x^2+3*a^2) =
    6*(a-b)*(x^2-a)+3*(a-b)^2 := by ring

/-- The signed ratio can hold even when the separate time test fails. -/
theorem ratio (u p : R) : p*u^4=p*(u^2)^2 := by ring

/-- Any quadratic reciprocal has vanishing third difference on
equally spaced clock marks, even with unknown offset and scale. -/
theorem clock (a b c t h : R) :
    let f := fun x : R => a+b*x+c*x^2
    f (t+3*h)-3*f (t+2*h)+3*f (t+h)-f t=0 := by dsimp; ring

assert_no_sorry regional
assert_no_sorry responses
assert_no_sorry determinant
assert_no_sorry subtraction
assert_no_sorry ratio
assert_no_sorry clock

end ReciprocalSeamV4.WickContact
