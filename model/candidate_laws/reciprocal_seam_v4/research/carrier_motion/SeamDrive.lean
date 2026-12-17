import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamDrive

variable {R : Type} [CommRing R]

/-- Two separated launches determine both coefficients, after clearing the sine. -/
theorem delay (f g c s : R) :
    let a := f + c*g
    let b := -s*g
    s*a + c*b = s*f ∧ -b = s*g := by
  dsimp
  constructor <;> ring

/-- The weight of a conjugate pair of launches, for any oriented gain. -/
theorem temporal (a b c d x y : R) :
    let u := a*x+b*y
    let v := c*x+d*y
    d*u-b*v=(a*d-b*c)*x ∧ a*v-c*u=(a*d-b*c)*y := by
  dsimp
  constructor <;> ring

/-- The square and the fourth comparison are separately controllable. -/
theorem separate (x : R) :
    16*x^2-(2*x)^2=12*x^2 ∧ 16*x^4-(2*x)^4=0 ∧
    (2*x)^2-4*x^2=0 ∧ (2*x)^4-4*x^4=12*x^4 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- Four groups cancel the second moment while the fourth keeps the orientation. -/
theorem directed (u v : R) :
    (2*u+v)^2-(2*u-v)^2-(u+2*v)^2+(u-2*v)^2=0 ∧
    (2*u+v)^4-(2*u-v)^4-(u+2*v)^4+(u-2*v)^4=48*u*v*(u^2-v^2) := by
  constructor <;> ring

/-- U and V are the real quadratures of the positive signal x and its conjugate y.
The hypothesis records the multiplication by the imaginary unit in V. -/
theorem analytic (x y i v : R) (hs : v^2 = -(x-y)^2) (hv : v=i*(x-y)) :
    let u := x+y
    u^2-v^2=2*(x^2+y^2) ∧ u*v*(u^2-v^2)=2*i*(x^4-y^4) := by
  dsimp
  rw [hs, hv]
  constructor <;> ring

/-- The two projected plane amplitudes separate the two propagation directions. -/
theorem polar (x y i q : R) (hi : i^2 = -1) :
    let a := x+y
    let b := i*q*(x-y)
    q*a-i*b = 2*q*x ∧ q*a+i*b = 2*q*y := by
  dsimp
  have h : i*(i*q*(x-y))= -q*(x-y) := by
    calc
      _ = i^2*q*(x-y) := by ring
      _ = _ := by rw [hi]; ring
  rw [h]
  constructor <;> ring

/-- The first and second angular moments of the polynomial tilt after symmetric averaging. -/
theorem tilt (k x : R) :
    (1+k*x)^2+(1-k*x)^2=2*(1+k^2*x^2) ∧
    x*(1+k*x)^2-x*(1-k*x)^2=4*k*x^2 := by
  constructor <;> ring

assert_no_sorry delay
assert_no_sorry temporal
assert_no_sorry separate
assert_no_sorry directed
assert_no_sorry analytic
assert_no_sorry polar
assert_no_sorry tilt

end ReciprocalSeamV4.SeamDrive
