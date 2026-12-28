import Mathlib.Tactic.Abel
import Mathlib.Algebra.Ring.Basic

/-! # Bright and complementary outputs for opposite half-turn orders

P selects the incoming sector. The first gate is 2P − 1 after dropping its
common unit scalar. Both arms use that gate and B once. The balanced readout
adds or subtracts the two orders and divides by two. These are unnormalized
amplitude identities; a calibrated phase, unitary gates and a probability
instrument relate them to observer frequencies.
-/

namespace OPH.OrderedTurns

variable {R : Type*} [Ring R]

/-- On the incoming sector the order-sum amplitude is twice the component
returned to that same sector by B. No rank or ambient dimension is assumed. -/
theorem bright (P B : R) (hP : P * P = P) :
    ((2 * P - 1) * B + B * (2 * P - 1)) * P = 2 * P * B * P := by
  simp only [two_mul, add_mul, sub_mul, mul_add, mul_sub, mul_one, one_mul, mul_assoc, hP]
  abel

/-- The complementary difference selects the part leaving the incident sector,
up to a common sign convention for the other output. -/
theorem complementary (P B : R) (hP : P * P = P) :
    (B * (2 * P - 1) - (2 * P - 1) * B) * P = 2 * (1 - P) * B * P := by
  simp only [two_mul, add_mul, sub_mul, mul_add, mul_sub, mul_one, one_mul, mul_assoc, hP]
  abel

end OPH.OrderedTurns
