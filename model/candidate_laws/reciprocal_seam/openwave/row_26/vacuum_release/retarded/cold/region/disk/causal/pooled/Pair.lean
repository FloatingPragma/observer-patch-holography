import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Scalar deductions from the operator inequalities and angular
factorization in NOTE.md. No hypothesis about a bulk metric. -/
namespace ReciprocalSeam.Disk.Causal.Pooled
set_option autoImplicit false

/-- For a signed preparation, move mass between two source labels.
The gain is first order whereas the entropy price is second order. -/
theorem strictLoss (out blank b cost e : ℝ)
    (forget : out ≤ blank - 2*e*b + e^2*cost)
    (step : 0 < e) (small : e*cost < 2*b) : out < blank := by
  nlinarith [mul_lt_mul_of_pos_left small step]

/-- The result also bounds the second-order loss for a scaled probe
when e and the positive cross coefficient scale with that probe. -/
theorem weakLoss (out blank b cost e t gap : ℝ)
    (forget : out ≤ blank - 2*(e*t)*(b*t) + (e*t)^2*cost)
    (margin : gap ≤ 2*e*b - e^2*cost) :
    out ≤ blank - gap*t^2 := by
  linarith [show gap*t^2 ≤ (2*e*b-e^2*cost)*t^2 from
    mul_le_mul_of_nonneg_right margin (sq_nonneg t)]

/-- Equal single probes under half turn and parity. A local price
would add on the disjoint opposite-sign pair, which has zero change. -/
theorem incompatible (x y odd : ℝ) (rotation : x = y)
    (cancel : odd = 0) (loss : x < 0) : odd ≠ x + y := by
  linarith

/-- Even without parity of the reference, one can symmetrize the kicks.
The same cancellation applies to a difference of two ages. -/
theorem localBound (x y odd err : ℝ) (rotation : x = y)
    (cancel : odd = 0) (lo : -err ≤ odd-x-y) (hi : odd-x-y ≤ err) :
    -err ≤ 2*x ∧ 2*x ≤ err := by
  constructor <;> linarith

/-- Extract a common local gain h and a pooled quadratic gain m. -/
theorem recover (same opposite h m : ℝ)
    (plus : same = 2*h+4*m) (minus : opposite = 2*h) :
    2*h = opposite ∧ 4*m = same-opposite := by
  constructor <;> linarith

assert_no_sorry strictLoss
assert_no_sorry weakLoss
assert_no_sorry incompatible
assert_no_sorry localBound
assert_no_sorry recover
end ReciprocalSeam.Disk.Causal.Pooled
