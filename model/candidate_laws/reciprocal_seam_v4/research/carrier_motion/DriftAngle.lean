import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.DriftAngle

variable {R : Type} [CommRing R]

/-- Five disjoint-sighting comparisons recover twice one squared leg. -/
theorem loop (a b c d e : R) :
    (a+b)-(b+c)+(c+d)-(d+e)+(e+a)=2*a := by ring

/-- Remove the common gain of two late cumulative gates. -/
theorem gate (x y t gain : R) :
    x*(gain*(y-t))-y*(gain*(x-t))=t*(gain*(y-t)-gain*(x-t)) := by ring

/-- Polynomial behind the two-lag inverse, clearing the common divisor. -/
theorem ratio (a b : R) :
    let re := (5+a)*(5+b)-12^2-(9+a)*(9+b)
    let im := 12*(10+a+b)
    12*(3*im-re)=(14+a+b)*(-im-3*re) := by
  dsimp
  ring

/-- Paired and crossed squared delays in one Cartesian component. -/
theorem assignment (m u v : R) :
    (m+u-v)^2+(m-u+v)^2=2*(m^2+(u-v)^2) ∧
    (m+u-v)^2+(m-u+v)^2+(m+u+v)^2+(m-u-v)^2=
      4*(m^2+u^2+v^2) := by
  constructor <;> ring

/-- Sum of four legs minus twice the product of the internal lengths. -/
theorem range (base c u v : R) :
    2*(base+u^2+v^2-2*c)+2*(base+u^2+v^2+2*c)-2*(2*u)*(2*v)=
      4*(base+(u-v)^2) := by ring

/-- Polarization after projection to the BCD triangle. -/
theorem projection (a b c x y u v : R) :
    c*(a*x+b*y)*(a*u+b*v)+a*(b*x+c*y)*(b*u+c*v)-
    b*((a*x+b*y)*(b*u+c*v)+(b*x+c*y)*(a*u+b*v))=
    (a*c-b^2)*(a*x*u+b*(x*v+y*u)+c*y*v) := by ring

/-- The circular index bounds the sum of the trigger indices by Cauchy. -/
theorem trigger (i j : R) :
    2*(i^2+j^2)-(i+j)^2=(i-j)^2 ∧
      (i-1)^2+(j-1)^2=i^2+j^2-2*(i+j)+2 := by
  constructor <;> ring

assert_no_sorry trigger
assert_no_sorry loop
assert_no_sorry gate
assert_no_sorry ratio
assert_no_sorry assignment
assert_no_sorry range
assert_no_sorry projection

end ReciprocalSeamV4.DriftAngle
