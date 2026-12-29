import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace DoorCycle

/-- Three real differences on the same three absolutely prepared references. -/
theorem cycle_sum {x y z a b c : ℝ} (h₀ : x-y=a) (h₁ : y-z=b) (h₂ : z-x=c) :
    a+b+c=0 := by linarith

/-- A common scalar increment attached only to the modular reading must fit
    all three types of observed windings, allowing different baseline meters. -/
theorem no_sign_only_readout {plus minus quiet : ℝ}
    (hp : plus+plus+plus=0) (hm : minus+minus+minus=0)
    (hz : minus+quiet+plus=0) :
    plus=0 ∧ minus=0 ∧ quiet=0 := by
  constructor
  · linarith
  constructor <;> linarith

/-- The mean squared discrepancy from equal real gains on a closed triad is
    at least the square of the claimed gain. The three baseline values vary freely. -/
theorem squared_error (x y z gain : ℝ) :
    3 * gain^2 ≤ ((x-y)-gain)^2 + ((y-z)-gain)^2 + ((z-x)-gain)^2 := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

end DoorCycle
