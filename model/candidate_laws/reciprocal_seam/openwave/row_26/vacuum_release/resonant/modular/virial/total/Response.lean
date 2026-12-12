import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.Operation

/-- Differential of the two real transfers under a common local exposure
weight and a change of the unit-transfer log overlap. -/
theorem weighted (x y w k : ℝ) :
    -((w+k)*x + (w+16*k)*y)/2 = w*(-(x+y)/2) - k*(x+16*y)/2 := by
  ring

/-- Every sector diagonal term, including a support cost, cancels at equal
sector probabilities. The result holds for any assigned real cost there. -/
theorem diagonal (p q c : ℝ) (same : p = q) : c*p - c*q = 0 := by
  rw [same, sub_self]

/-- The zero weak signal kills every common dressing derivative, while
the time reading is still nonzero if the four-unit transfer changes. -/
theorem response (x y w k : ℝ) (weak : x+16*y=0) :
    -((w+k)*x + (w+16*k)*y)/2 = w*15*y/2 := by
  rw [weighted, weak, mul_zero, zero_div, sub_zero]
  have h : x = -16*y := by linarith
  rw [h]
  ring

/-- Infinitesimal changes of frame enter through a commutator. On an
eigenspace an eigenbra and an eigenket give opposite contributions. -/
theorem diagonal_frame {A : Type*} [Ring A] (p k h r : A)
    (left : p*h = r*p) (right : h*p = p*r) (central : r*(p*k*p) = p*k*p*r) :
    p * (h*k - k*h) * p = 0 := by
  rw [mul_sub, sub_mul, ← mul_assoc p h k, left]
  simp only [mul_assoc] at central ⊢
  rw [right, central]
  simp

assert_no_sorry response
assert_no_sorry diagonal_frame
end OPH.ReciprocalSeam.Operation
