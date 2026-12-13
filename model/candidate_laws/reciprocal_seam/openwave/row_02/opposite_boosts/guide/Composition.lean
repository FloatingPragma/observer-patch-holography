import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! Even energy readings for two signed boosts. Each pair has mean γ times
the incoming energy, with an arbitrary sign-odd momentum term. The same
gain and zero must apply to all readings. -/

namespace ReciprocalSeam.EvenBoosts

/-- The second pair can see different momentum components for each first sign.
The two γ factors need no independent numerical calibration for this identity. -/
theorem recover (E z a b p q r s : ℝ) :
    let A := a * E + p
    let A' := a * E - p
    let D := (A + z) + (A' + z) - 2 * (E + z)
    let F := (b*E + q + z) + (b*E - q + z) - 2 * (E + z)
    let T := (b*A+r+z) + (b*A-r+z) + (b*A'+s+z) + (b*A'-s+z) - 4*(E+z)
    E * (T - 2*D - 2*F) = D * F := by
  dsimp
  ring

/-- One repeated boost has opposite-sign outputs at the central setting.
For any positive incoming energy the held pair must grow more than fourfold. -/
theorem repeated {E D held : ℝ} (h : E * (held - 4*D) = D^2)
    (he : 0 < E) (hd : D ≠ 0) : 4*D < held := by
  have hp : 0 < E * (held - 4*D) := h.symm ▸ sq_pos_of_ne_zero hd
  exact sub_pos.mp (pos_of_mul_pos_right hp he.le)

/-- In exchange units each signed pair gives 2(1−cos k). The sum of the
four combined readings follows from the cosine addition formula. -/
theorem guide (x y : ℝ) :
    4*(1-x*y) - 2*(2*(1-x)) - 2*(2*(1-y)) = -(2*(1-x))*(2*(1-y)) := by
  ring

end ReciprocalSeam.EvenBoosts
