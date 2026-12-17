import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PairHistory

/-- Two transverse readings have opposite cross terms. -/
theorem apertures (x y z u : ℝ) :
    (1+u)/2*(x^2+(y-z)^2)+(1-u)/2*(x^2+(y+z)^2) =
    x^2+(y-u*z)^2+(1-u^2)*z^2 := by ring

/-- Invert the real and imaginary parts of the inverse square
of a normalized ordered reading. A is width squared plus range squared. -/
theorem ratio (x y A b : ℝ) (hy : y ≠ 0) (hb : b ≠ 0) :
    let re := 1 + b*(2*A*x+x^2-y^2)
    let im := b*(2*A*y+2*x*y)
    (1-re+x*im/y)/(x^2+y^2)=b ∧ im/(2*y*b)-x=A := by
  have hn : x^2+y^2 ≠ 0 := by nlinarith [sq_nonneg x, sq_pos_of_ne_zero hy]
  dsimp
  constructor <;> field_simp <;> ring

/-- Three matched clock rates at equal optical spacing. -/
theorem difference (A B C t d : ℝ) :
    let W := fun x => A*x^2+B*x+C
    W (t+2*d)-2*W (t+d)+W t=2*A*d^2 := by dsimp; ring

theorem linear (A B C t d : ℝ) (hd : d ≠ 0)
    (h : let W := fun x => A*x^2+B*x+C
         W (t+2*d)-2*W (t+d)+W t=0) : A = 0 := by
  have h0 := (difference A B C t d).symm.trans h
  exact (mul_eq_zero.mp ((mul_eq_zero.mp h0).resolve_right
    (pow_ne_zero _ hd))).resolve_left (by norm_num)

/-- For a finite history the consecutive increments have a known ratio.
v is the first cross ratio and R the modular step factor. -/
theorem increment (a b v R : ℝ) (hv : 0 < v) (hr : 1 < R) :
    let t := fun z => (a+b*z)/(1+z)
    (t (v*R^2)-t (v*R))*(1+v*R^2) =
      R*(1+v)*(t (v*R)-t v) := by
  have hp : 0 < R := by linarith
  have h1 : 1+v ≠ 0 := by linarith
  have h2 : 1+v*R ≠ 0 := by linarith [mul_pos hv hp]
  have h3 : 1+v*R^2 ≠ 0 := by linarith [mul_pos hv (sq_pos_of_pos hp)]
  dsimp
  field_simp
  ring

/-- With a known modular step a bounded interval gives a ratio
strictly above the past half-line prediction, after clearing factors. -/
theorem threeMarks (v R : ℝ) (hr : 1 < R) :
    1+v*R^2 < R*(R*(1+v)) := by
  linarith [mul_pos (show 0 < R-1 by linarith) (show 0 < R+1 by linarith)]

/-- The two ratios differ strictly after clearing the positive denominators. -/
theorem fourMarks (v R : ℝ) (hv : 0 < v) (hr : 1 < R) :
    R*(1+v*R)*(1+v*R^2) < R*(1+v)*(1+v*R^3) := by
  have positive := mul_pos (mul_pos hv (show 0 < R by linarith))
    (mul_pos (sq_pos_of_pos (show 0 < R-1 by linarith))
      (show 0 < R+1 by linarith))
  linarith only [show 0 < v*R*((R-1)^2*(R+1)) from positive]

/-- A decreasing affine inverse lapse has one future tip. -/
theorem tip (b t r : ℝ) (hr : r < 1) :
    t + ((b - r*(b-t))-t)/(1-r)=b := by
  have h : 1-r ≠ 0 := by linarith
  field_simp
  ring

/-- r and s are the two ratios measured at four clock marks.
The denominator stays positive even at r=s<1. -/
theorem defect (r s : ℝ) :
    (1+r)^2*((1+r)*(1+s)-4*s) - (1-r)^2*(1+r)*(1+s)
     = 4*(1+r)*(r-s) := by ring

theorem denominator (r s : ℝ) (hs : 0 < s) (hsr : s ≤ r) (hr : r < 1) :
    0 < (1+r)*(1+s)-4*s := by
  have h : 0 < (1-s)^2 := sq_pos_of_pos (by linarith)
  have hb : 0 ≤ (r-s)*(1+s) := mul_nonneg (by linarith) (by linarith)
  linarith

/-- The invariant combination (ell H)^2 + 2 ell^2 dH/dtau. -/
theorem intervalExpansion (x : ℝ) : (2*x-1)^2+4*x*(1-x) = 1 := by ring

assert_no_sorry defect
assert_no_sorry denominator
assert_no_sorry intervalExpansion
assert_no_sorry apertures
assert_no_sorry ratio
assert_no_sorry difference
assert_no_sorry linear
assert_no_sorry increment
assert_no_sorry threeMarks
assert_no_sorry fourMarks
assert_no_sorry tip

end ReciprocalSeamV4.PairHistory
