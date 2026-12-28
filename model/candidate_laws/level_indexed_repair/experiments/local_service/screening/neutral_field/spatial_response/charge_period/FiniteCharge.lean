import Mathlib.Data.Real.Basic

/-! An additive real reading of a post-clearance class of finite exponent vanishes.
The finite exponent and the class operation must be established by the experiment's
full-turn theorem, not assumed of arbitrary record histories. -/

namespace OPH.PaidDoorTurns

theorem realReading_eq_zero {G : Type*} [AddCommMonoid G] (reading : G →+ ℝ)
    {period : ℕ} (period_ne_zero : period ≠ 0) (returns : ∀ g : G, period • g = 0)
    (g : G) : reading g = 0 := by
  have h := congrArg reading (returns g)
  rw [map_nsmul, map_zero, nsmul_eq_mul] at h
  exact (mul_eq_zero.mp h).resolve_left (Nat.cast_ne_zero.mpr period_ne_zero)

end OPH.PaidDoorTurns
