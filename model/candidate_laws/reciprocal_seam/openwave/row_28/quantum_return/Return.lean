import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite decoding bound for the two returns. Reference coordinates and a
tail bound are hypotheses. No premise bounds the number of messages. -/

namespace ReciprocalSeam.Return
open Finset
variable {ι : Type*}

/-- One row of a joint receiver on retained coordinates. Apply to absolute
values after moving sqrt(reference mass) from the input to the receiver.
The first factor includes the square root of the classical likelihood. -/
theorem retained (s : Finset ι) (input receiver : ι → ℝ) (cap : ℝ)
    (h : ∑ i ∈ s, input i ^ 2 ≤ cap) :
    (∑ i ∈ s, input i * receiver i) ^ 2 ≤ cap * ∑ i ∈ s, receiver i ^ 2 :=
  (sum_mul_sq_le_sq_mul_sq s input receiver).trans
    (mul_le_mul_of_nonneg_right h (sum_nonneg fun _ _ => sq_nonneg _))

/-- The discarded components interfere with the retained components. -/
theorem recombine (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith only [sq_nonneg (a-b)]

/-- At least 99 percent success per message, at most 1/4 discarded
probability, and a common receiver with budget summed over all messages. -/
theorem packing (messages : Finset ι) (kept lost : ι → ℝ) (cap : ℝ)
    (readable : ∀ i ∈ messages, (0.99:ℝ) ≤ 2*(kept i + lost i))
    (tail : ∀ i ∈ messages, lost i ≤ 1/4)
    (common : ∑ i ∈ messages, kept i ≤ cap) :
    (messages.card : ℝ) * 0.245 ≤ cap := by
  have h : ∑ _i ∈ messages, (0.245 : ℝ) ≤ ∑ i ∈ messages, kept i := by
    exact sum_le_sum fun i hi => by linarith [readable i hi, tail i hi]
  simpa only [sum_const, nsmul_eq_mul] using h.trans common

/-- Upper rounded rates on the independent Level 202 branch. -/
theorem shortfall {k h f cost : ℝ} (pairs : k ≤ 0.047348)
    (held : h ≤ 0.170119) (formed : f ≤ 0.013750)
    (bound : cost ≤ 0.69315*k + 2.035*h + 2.001*f + 0.000001) :
    cost + 0.00121 < 0.40774206035 := by
  linarith

assert_no_sorry retained
assert_no_sorry recombine
assert_no_sorry packing
assert_no_sorry shortfall
end ReciprocalSeam.Return
