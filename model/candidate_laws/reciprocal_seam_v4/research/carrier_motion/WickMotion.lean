import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.WickMotion

variable {R : Type} [CommRing R]

/-- The log of a coherent arm is quadratic in the residence.
The coefficient of the square determines the interpolation correction. -/
theorem pilot (a b d t : R) :
    (1-t)*a + t*(a+b-d) + t*(1-t)*d = a+b*t-d*t^2 := by ring

/-- The two occupation tests use the difference of residence fractions. -/
theorem discount (t s : R) :
    t^2+s^2-2*t*s=(t-s)^2 := by ring

/-- Removing the common variance also removes the binary shift variance
in the square. -/
theorem square (u d v : R) :
    (u+d)^2+v+(u-d)^2+v-2*(v+d^2)=2*u^2 := by ring

/-- The same unread shift leaves a known fourth cumulant. -/
theorem fourth (u d e : R) :
    let f := fun x : R => x^4-6*(d^2+e)*x^2+3*(d^2+e)^2
    f (u+d)+f (u-d)=2*(u^4-6*e*u^2+3*e^2-2*d^4) := by
  dsimp
  ring

/-- A single coherent response forces a zero minor. -/
theorem single (a x : R) :
    a*(a*x^4)-(a*x^2)^2=0 := by ring

/-- The imaginary part of conjugate square times fourth is unchanged
by any common reference rotation. -/
theorem relative (x y u v c s : R) (h : c*c+s*s=1) :
    (c*x-s*y)*(s*u+c*v)-(s*x+c*y)*(c*u-s*v)=x*v-y*u := by
  calc
    _ = (c*c+s*s)*(x*v-y*u) := by ring
    _ = _ := by rw [h,one_mul]

/-- The first centroid displacement is the occupied fraction of the link. -/
theorem centre (p x y : R) : (1-p)*x+p*y-x=p*(y-x) := by ring

assert_no_sorry pilot
assert_no_sorry discount
assert_no_sorry square
assert_no_sorry fourth
assert_no_sorry single
assert_no_sorry relative
assert_no_sorry centre

end ReciprocalSeamV4.WickMotion
