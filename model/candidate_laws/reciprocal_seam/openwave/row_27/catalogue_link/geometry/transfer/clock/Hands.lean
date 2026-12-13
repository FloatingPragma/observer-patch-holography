import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.TransferHands
set_option autoImplicit false

theorem separate (a x y : ℝ) :
    let p := a+x+y
    let q := a+x-y
    let r := a-x+y
    let s := a-x-y
    (p+q+r+s)/4=a ∧ (p+q-r-s)/4=x ∧ (p-q+r-s)/4=y := by
  dsimp
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- Extract a constant term from three full-exchange calibrations. -/
theorem project (a b c : ℝ) :
    let d := a+b+c
    let e := a+(1-4/9)*b+(1-7/9)*c
    let f := a+(1-3*4/9+4^2/81)*b+(1-3*7/9+7^2/81)*c
    (91*d-144*e+81*f)/28=a := by
  dsimp
  ring

theorem rate (q s g n R h j : ℝ) :
    -(2*n*q*g+q^2*h+q*s*j)/108+(q^2*(h-n*R)+q*s*j)/108 =
       -n*(2*q*g+q^2*R)/108 := by ring

theorem detour (q g : ℝ) :
    -(2*q*g+5*q^2)/108 - (-(2*q*g+3*q^2)/108) = -q^2/54 := by ring

theorem observed :
    (101:ℝ)/120960-(-379/120960)=1/252 ∧
    (5-2)*((101:ℝ)/120960-(-379/120960))=1/84 := by
  norm_num

theorem unequal (a b l : ℝ) (scale : l>0) (light : 0<a) (heavy : b<0) :
    a ≠ l*b := by
  linarith [mul_neg_of_pos_of_neg scale heavy]

assert_no_sorry separate
assert_no_sorry project
assert_no_sorry rate
assert_no_sorry detour
assert_no_sorry observed
assert_no_sorry unequal
end ReciprocalSeam.TransferHands
