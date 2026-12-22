import Mathlib

namespace DelayedFieldApertures

/-- For a quarter-step field clock and twice the curl Gram operator, scaling
successive potentials by powers of 32 gives the integer recurrence. -/
theorem dyadic_step (v older gram_v scale : ℚ) (nonzero : scale ≠ 0) :
    (64 * v - gram_v - 1024 * older) / (32 * scale) =
      2 * (v / scale) - older / (scale / 32) - (gram_v / scale) / 32 := by
  field_simp
  ring

/-- Separate cold pickups on the same normalized source leave an exact
source budget in every aperture. Their gains need not be monotone. -/
theorem load_budget (charge midpoint : ℚ) :
    midpoint ^ 2 / 2 + (charge - midpoint ^ 2 / 2) = charge := by
  ring

/-- If every coefficient sees a zero early cross moment, a finite sum of
those moments has no detectable projected response. -/
theorem zero_early_projection {Order : Type*} [Fintype Order]
    (moment weight : Order → ℚ) (zero : ∀ j, moment j = 0) :
    (∑ j, weight j * moment j) = 0 := by
  simp [zero]

end DelayedFieldApertures
