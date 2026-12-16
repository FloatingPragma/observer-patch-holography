import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Reciprocal electric swap and the question of a fair terminal reading.
Work in the odd load sector. P is the left-extra event. S includes the
electric shift. The parity analyser is a supplied projective instrument. -/

namespace ReciprocalSeam.TieCost

section
variable {A : Type*} [Ring A]

/-- If S exchanges the left and right events, the two anticommutators simplify. -/
theorem cross (S P : A) (invol : S*S=1) (flip : S*P*S=1-P) :
    P*S+S*P=S := by
  have h : S*P*S*S = (1-P)*S := congrArg (· * S) flip
  rw [mul_assoc (S*P), invol, mul_one, sub_mul, one_mul] at h
  rw [h]
  abel

/-- With Q = 1 ± S, Q P Q = Q. Dividing by four gives the joint
effect (Q/2) P (Q/2) equal to half of the reported sign effect Q/2. -/
theorem parity (S P : A) (invol : S*S=1) (flip : S*P*S=1-P) :
    (1+S)*P*(1+S)=1+S ∧ (1-S)*P*(1-S)=1-S := by
  have h := cross S P invol flip
  constructor
  · calc
      _ = P + (P*S + S*P) + S*P*S := by noncomm_ring
      _ = 1+S := by rw [h,flip]; abel
  · calc
      _ = P - (P*S + S*P) + S*P*S := by noncomm_ring
      _ = 1-S := by rw [h,flip]; abel

/-- Without selection, the sign readout averages every question with
its swapped version. No commutation of that question with S is assumed. -/
theorem channel (S X : A) :
    (1+S)*X*(1+S)+(1-S)*X*(1-S)=2*(X+S*X*S) := by
  noncomm_ring
end

/-- A granted switch after a fair request occurs with half the conditional
grant probability. Refusals remain among the outcomes. -/
theorem grants (p : ℝ) : (1/2:ℝ)*p=1/2 ↔ p=1 := by
  constructor <;> intro h <;> linarith only [h]

/-- A fair response has the same mean electric cost for every instrument
realizing these sharp alternatives at fixed incident field. -/
theorem price (χ E j : ℝ) :
    (χ*E^2 + χ*(E+j)^2)/2 - χ*E^2 = χ*j*(2*E+j)/2 := by
  ring

theorem odd_cost (E k : ℤ) : (2*k+1)*(2*E+(2*k+1)) ≠ 0 := by
  apply mul_ne_zero <;> omega

/-- At an isolated contact the exchange energy g(1−s) with |s| ≤ 1 can
compensate a sharp-start fair electric gain only inside this interval. -/
theorem compensation (w g s : ℝ) (rate : 0 ≤ g) (lo : -1 ≤ s) (hi : s ≤ 1)
    (pay : w + g*(1-s) = g) : -g ≤ w ∧ w ≤ g := by
  constructor
  · nlinarith only [pay,mul_le_mul_of_nonneg_left lo rate]
  · nlinarith only [pay,mul_le_mul_of_nonneg_left hi rate]

assert_no_sorry cross
assert_no_sorry parity
assert_no_sorry channel
assert_no_sorry grants
assert_no_sorry price
assert_no_sorry odd_cost
assert_no_sorry compensation

end ReciprocalSeam.TieCost
