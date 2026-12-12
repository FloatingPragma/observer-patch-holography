import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Numerical losses in the two-cluster argument. The trial energy,
IMS split, weighted conjugation and identification map are proved in NOTE. -/
namespace ReciprocalSeam.SharpPair
set_option autoImplicit false

theorem cost (E z h : ℝ) (trial : E ≤ 29859/581) (window : z ≤ 2*E+1/200)
    (split : E+51481/1000 - 6*10/(8*24^2) ≤ h) :
    7/100 ≤ h-z ∧ 3/200 ≤ h-z - 12*((11/10 + 10/11)/2 - 1) := by
  constructor <;> linarith

theorem oneTail (u w : ℝ) (triangle : w ≤ 1+u)
    (ims : (51481/1000 - 51399/1000)*u^2 ≤ 6*((11/10 + 10/11)/2 - 1)*w^2) :
    w ≤ 5/2 := by
  by_contra! h
  have hu : 0 < u - 3/5*w := by linarith
  nlinarith [mul_pos hu (show 0 < u+3/5*w by linarith)]

theorem channel (e t r b : ℝ)
    (tail : t ≤ 12*(200/3)*b)
    (error : r ≤ 24*t)
    (projection : e ≤ (1+12*(100/7))*r) :
    e ≤ 24*(1+12*(100/7))*12*(200/3)*b := by linarith

theorem sweep (a b z v w : ℝ) (left : -a ≤ v-z ∧ v-z ≤ a)
    (right : -b ≤ w-z ∧ w-z ≤ b) :
    -(a+b) ≤ w-v ∧ w-v ≤ a+b := by
  constructor <;> linarith

assert_no_sorry cost
assert_no_sorry oneTail
assert_no_sorry channel
assert_no_sorry sweep
end ReciprocalSeam.SharpPair
