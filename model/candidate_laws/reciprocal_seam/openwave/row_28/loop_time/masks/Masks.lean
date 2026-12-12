import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace LoopMasks

/-- Zero local loss at a positive weight forces a sharp mask. -/
theorem sharp {a u : ℝ} (ha : 0 < a) (lo : 0 ≤ u) (hi : u ≤ 1) :
    0 ≤ a*u*(1-u) ∧ (a*u*(1-u)=0 ↔ u=0 ∨ u=1) := by
  refine ⟨mul_nonneg (mul_nonneg ha.le lo) (sub_nonneg.mpr hi), ?_⟩
  rw [mul_eq_zero, mul_eq_zero, sub_eq_zero]
  simp [ha.ne', eq_comm]

/-- Positive Q and R are the two squared norms. Cleared denominators
for the failure of additivity of the normalized participation area. -/
theorem split (p q Q R : ℝ) :
    p^2*R*(Q+R) + q^2*Q*(Q+R) - (p+q)^2*Q*R = (p*R-q*Q)^2 := by
  ring

/-- A fixed known dark reference reads the missing mean by polarization.
Here responses are multiplied by W. -/
theorem cross {W p a Q plus minus : ℝ}
    (hp : plus = W*(Q+a) - (p+a)^2)
    (hm : minus = W*(Q+a) - (p-a)^2) :
    minus - plus = 4*a*p := by
  rw [hp,hm]
  ring

/-- Common within-arm variance cancels from a randomized launch. -/
theorem mixture (u x y v : ℝ) :
    (1-u)*(v+x^2) + u*(v+y^2) - ((1-u)*x+u*y)^2 - v =
      u*(1-u)*(y-x)^2 := by
  ring

theorem corrected {W p Q J noise : ℝ}
    (loop : W*(Q-J) = p^2) (second : noise = p-Q) :
    W*(J+noise) = p*(W-p) := by
  linear_combination -loop + W*second

assert_no_sorry sharp
assert_no_sorry split
assert_no_sorry cross
assert_no_sorry mixture
assert_no_sorry corrected
end LoopMasks
