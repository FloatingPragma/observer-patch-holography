import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamCount

theorem contrast (p q gain : ℝ) (h : p+q ≠ 0) (g : gain ≠ 0) :
    (gain*p-gain*q)/(gain*p+gain*q) = (p-q)/(p+q) := by
  rw [← mul_add, ← mul_sub]
  field_simp

theorem recover (i j r s x v : ℝ) :
    let a := i*x+r*v
    let b := j*x+s*v
    s*a-r*b=(i*s-j*r)*x ∧ i*b-j*a=(i*s-j*r)*v := by
  dsimp
  constructor <;> ring

theorem ambiguity (i r x v b : ℝ) :
    i*(x-r*b)+r*(v+i*b) = i*x+r*v := by ring

theorem exposure (a b : ℝ) : 0 ≤ (a^2+2*b^2)^2-8*(a*b)^2 := by
  nlinarith [sq_nonneg (a^2-2*b^2)]

theorem transport (d x t s v : ℝ) :
    d-(x+(t-s)*v) = (d-x)+(-v)*(t-s) := by ring

assert_no_sorry contrast
assert_no_sorry recover
assert_no_sorry ambiguity
assert_no_sorry exposure
assert_no_sorry transport

end ReciprocalSeamV4.SeamCount
