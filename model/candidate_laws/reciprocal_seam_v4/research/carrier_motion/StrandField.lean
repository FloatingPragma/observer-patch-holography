import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.StrandField

variable {R : Type} [CommRing R]

/-- Two fixed signs at the lower mark extract a linear response at the
other mark. The unit comparison removes both unknown arm gains. -/
theorem beat (j g h x y : R) :
    (j*g*x+h*y)^2-(j*g*x-h*y)^2=
      ((g+h)^2-(g-h)^2)*(j*x*y) := by ring

/-- Two receiving marks give the same response on interchanging their roles. -/
theorem change (j x y u v : R) : (j*x*y)*(u*v)=(j*u*v)*(x*y) := by ring

/-- Independent orientation changes drop out of the four-arm average. -/
theorem four (m u v : R) :
    (m-u-v)^2+(m-u+v)^2+(m+u-v)^2+(m+u+v)^2=
      4*(m^2+u^2+v^2) := by ring

/-- Sum after the correction from the two self echoes, in squared units. -/
theorem depth (m u v : R) :
    4*(m+u^2+v^2)-2*(2*u)*(2*v)=4*(m+(u-v)^2) := by ring

/-- A single separable local correction always has zero two-by-two minor. -/
theorem separable (a b x y : R) :
    (a*x)*(b*y)-(a*y)*(b*x)=0 := by ring

/-- A single missing arm removes all information on the signed input
at a receiver using the difference of the two intensities. -/
theorem disconnect (j x : R) : (j*x+0)^2-(j*x-0)^2=0 := by ring

/-- The cross product of the two time weights is the sum of the
two arm scores times a signed input, after clearing gains. -/
theorem linear (j g h a b : R) :
    2*((j*g+h)*(j*g*a+h*b)-(j*g-h)*(j*g*a-h*b))=
      ((g+h)^2-(g-h)^2)*(j*(a+b)) := by ring

/-- Two drives, normalizing both chords by three.
The arm scores in this identity are the unnormalized squares. -/
theorem moment (j z w a b c d : R) :
    4*j-j*(a+b)-j*(c+d)+18*(j*z)*w=
    j*(4-(a+b+c+d-2*(3*z)*(3*w))) := by ring

assert_no_sorry linear
assert_no_sorry moment
assert_no_sorry beat
assert_no_sorry change
assert_no_sorry four
assert_no_sorry depth
assert_no_sorry separable
assert_no_sorry disconnect

end ReciprocalSeamV4.StrandField
