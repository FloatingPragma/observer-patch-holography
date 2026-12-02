import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! What the recoil records identify, conditional on the positive mass shell.
Here `cp` is the magnitude of the transferred momentum times the light speed,
in the same energy units as the rest energy and kinetic gain. -/

namespace ReciprocalSeam.RecoilReadout

/-- Even a calibrated positive momentum reading is compatible with every
nonnegative rest energy when the corresponding kinetic gain is unread. -/
theorem impulse_alone (e cp : ℝ) (_he : 0 ≤ e) (hp : 0 < cp) :
    ∃ k : ℝ, 0 < k ∧ (e + k)^2 = e^2 + cp^2 := by
  have h := Real.sq_sqrt (show 0 ≤ e^2 + cp^2 by positivity)
  refine ⟨Real.sqrt (e^2 + cp^2) - e, sub_pos.mpr ?_, ?_⟩
  · by_contra! hle
    have hs := mul_self_le_mul_self (Real.sqrt_nonneg _) hle
    nlinarith [sq_pos_of_pos hp]
  · rw [show e + (Real.sqrt (e^2 + cp^2) - e) = Real.sqrt (e^2 + cp^2) by ring]
    exact h

/-- If a complete kinetic meter reads zero, the shell is compatible with
any rest energy at zero momentum and with none at nonzero momentum. -/
theorem zero_gain (e cp : ℝ) : (e + 0)^2 = e^2 + cp^2 ↔ cp = 0 := by
  simp

end ReciprocalSeam.RecoilReadout
