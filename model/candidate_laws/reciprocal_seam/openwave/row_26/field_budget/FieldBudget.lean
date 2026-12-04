import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! A local seam/face kernel for the already registered ordered Collider kicks.
The inputs are signed records at the named aperture. No physical work, stress
or proper duration is identified by these algebraic identities. -/
namespace OPH.ColliderFieldBudget

theorem seam_storage_change (e0 e1 h incoming : ℝ)
    (step : e1 = e0 + h * incoming) :
    (e1 ^ 2 - e0 ^ 2) / 2 = h * incoming * ((e1 + e0) / 2) := by
  rw [step]
  ring

theorem face_storage_change (b0 b1 b2 h c0 c1 : ℝ)
    (first : b1 = b0 - h * c0) (second : b2 = b1 - h * c1) :
    (b1 * b2 - b0 * b1) / 2 = -(h * b1 * ((c0 + c1) / 2)) := by
  rw [second, first]
  ring

theorem incidence_transfer_cancels (h b e0 e1 orientation : ℝ) :
    h * b * orientation * ((e0 + e1) / 2) +
      (-(h * b * (orientation * e0 + orientation * e1) / 2)) = 0 := by
  ring

end OPH.ColliderFieldBudget
