import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.ReachDepth

variable {R : Type} [CommRing R]

/-- Shifted fourth polynomial with the twelve-box moments inserted.
m4 is the fourth central moment and v the variance. -/
theorem fourth (x z v m4 : R) :
    (x^4+6*x^2*v+m4+z*(x^3+3*x*v)) -
      3*v*(2*(x^2+v)+z*x)+(6*v^2-m4) = (x+z)*x^3 := by ring

/-- The normalized even pair identifies its squared half separation. -/
theorem even (m s : R) :
    (m+s)^2 + (m-s)^2 - 2*m^2 = 2*s^2 := by ring

/-- The second and third odd moments identify the centre and squared
half separation with an arbitrary common multiplier. -/
theorem odd (m s k : R) :
    k*((m+s)^2-(m-s)^2)=2*m*(2*k*s) ∧
    k*((m+s)^3-(m-s)^3)=(3*m^2+s^2)*(2*k*s) := by
  constructor <;> ring

/-- The unshifted second moment gives a product independent of the
planar baseline. Duplicating a setting gives its square. -/
theorem product (u c d gain : R) :
    gain*((u+(d+c)^2)-(u+(d-c)^2))=4*gain*c*d := by ring

/-- Swapping the fourth settings cannot be seen on this pair. -/
theorem swap (u c d : R) :
    u+(d+c)^2=u+(c+d)^2 ∧ u+(d-c)^2=u+(c-d)^2 := by
  constructor <;> ring

/-- Subtract distances to the two on-plane anchors to determine the
projection of the unknown test along their common axis. -/
theorem axis (x y z d : R) :
    (x^2+y^2+z^2)+d^2-((x-d)^2+y^2+z^2)=2*d*x := by ring

assert_no_sorry fourth
assert_no_sorry even
assert_no_sorry odd
assert_no_sorry product
assert_no_sorry swap
assert_no_sorry axis

end ReciprocalSeamV4.ReachDepth
