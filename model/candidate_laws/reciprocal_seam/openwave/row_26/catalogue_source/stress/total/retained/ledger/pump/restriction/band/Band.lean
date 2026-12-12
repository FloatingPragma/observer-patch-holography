import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.RimBand
set_option autoImplicit false

/-- The scalar polynomial for a delay of k free counts is T_k(1-s/18).
    These four give the blank moments through degree three. -/
theorem moments (s : ℝ) :
    let c := 1-s/18
    let d := 2*c^2-1
    let e := 4*c^3-3*c
    18*(1-c)=s ∧ 162*(3-4*c+d)=s^2 ∧
    1458*(10-15*c+6*d-e)=s^3 := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

/-- Two flux values and two more neighbours in time recover both
    projections. x,y are the initial and next flux. -/
theorem outer (s x y : ℝ) :
    let u := (2-s/9)*x-y
    let v := (2-s/9)*y-x
    let p := 3*(x-y)
    let j := 12*x-9*(u+y)
    let k := 12*y-9*(x+v)
    j=(s-6)*x ∧ 3*(j-k)=(s-6)*p ∧
    j-3*(j-k)/6=(s-6)*(x-p/6) := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

/-- Numerator of the diagonal Schur resolvent. -/
theorem integral_parts (a b u c d : ℝ) :
    (c-a*d)*(b-u)+(b*d-c)*(a-u)=(b-a)*(c-u*d) := by ring

/-- A common tip offset and an arbitrary signed spatial second moment
    do not suffice even after allowing 0.01 per unit K on each score.
    The innermost duration t can be any positive real number. -/
theorem affine_obstruction (x y z t a b : ℝ)
    (hx : 2.69 ≤ x) (hy : y ≤ 4.37) (hz : 5.92 ≤ z)
    (ht : 0 < t) (ha : 1.32 ≤ a) (hb : a ≤ 1.322)
    (h1 : t*x = a*t^2+b)
    (h2 : (t+1)*y = a*(t+1)^2+b)
    (h3 : (t+2)*z = a*(t+2)^2+b) : False := by
  have first : t*(x-y+2*a)=y-a := by linear_combination h1 - h2
  have next : t*(x-2*y+z)=2*a-2*(z-y) := by
    linear_combination h1 - 2*h2 + h3
  have pos := mul_le_mul_of_nonneg_left
      (show 0.96 ≤ x-y+2*a by linarith) ht.le
  have neg := mul_le_mul_of_nonneg_left
      (show -0.13 ≤ x-2*y+z by linarith) ht.le
  linarith

/-- More than twice the first response, less than three times. -/
theorem growth (x z : ℝ) (hx : 2.709 ≤ x) (hX : x ≤ 2.719)
    (hz : 5.939 ≤ z) (hZ : z ≤ 6.293) : 2*x < z ∧ z < 3*x := by
  constructor <;> linarith

assert_no_sorry moments
assert_no_sorry outer
assert_no_sorry integral_parts
assert_no_sorry affine_obstruction
assert_no_sorry growth
end ReciprocalSeam.RimBand
