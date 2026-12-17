import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamRanges

variable {R : Type} [CommRing R]

theorem reciprocal (t s r : R) :
    let f := r+s-t
    let b := r+t-s
    f+b=2*r ∧ f-b=2*(s-t) := by
  dsimp
  constructor <;> ring

/-- Squared distances to three base settings fix both planar components.
The signs of the residual heights remain independent without a cross link. -/
theorem distances (x y z d a b : R) :
    let l := x^2+y^2+z^2
    let r := (x-d)^2+y^2+z^2
    let s := (x-a)^2+(y-b)^2+z^2
    l+d^2-r=2*d*x ∧ (x-a)^2+b^2+(l-x^2)-s=2*b*y := by
  dsimp
  constructor <;> ring

theorem mirror (p h k : R) :
    (p+(h+k)^2)-(p+(h-k)^2)=4*h*k := by ring

/-- For an arbitrary additional coordinate, separation approaching the
opposite-side extreme controls the square of that coordinate. -/
theorem residual (h a b : R) :
    let k2 := a^2+b^2
    let dist2 := (h-a)^2+b^2
    4*h^2*k2-(h^2+k2-dist2)^2=4*h^2*b^2 := by dsimp; ring

theorem frame (x y z u v w d : R) :
    ((d-x)-(d-u))^2+(y-v)^2+(z-w)^2
        = (x-u)^2+(y-v)^2+(z-w)^2 := by ring

/-- Unit material arms with common inner product -g have centre differences
of squared length 2+2g and mutual product 1+g. -/
theorem triangle (g : R) :
    (1-(-g)-(-g)+1) = 2*(1+g) ∧ (1-(-g)-(-g)+(-g))=(1+g) := by
  constructor <;> ring

assert_no_sorry reciprocal
assert_no_sorry distances
assert_no_sorry mirror
assert_no_sorry residual
assert_no_sorry frame
assert_no_sorry triangle

end ReciprocalSeamV4.SeamRanges
