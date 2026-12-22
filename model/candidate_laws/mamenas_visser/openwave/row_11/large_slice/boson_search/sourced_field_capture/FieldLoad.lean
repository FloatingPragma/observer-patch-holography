import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace OPH.MamenasVisser.FieldLoad

/-- The signed current impulse is the incident field quadrature minus the
    old store amplitude. Its field work and the independently read change
    of the quarter-turn store cancel. -/
theorem quarter_turn_work (fieldIn storeIn : ℝ) :
    let impulse := fieldIn - storeIn
    let actualMidpoint := fieldIn - impulse / 2
    let storeOut := -fieldIn
    (-(impulse * actualMidpoint)) + (storeOut ^ 2 - storeIn ^ 2) / 2 = 0 := by
  dsimp
  ring

/-- A cold pickup absorbs the square of the incident quadrature in the
    supplied energy normalization. -/
theorem cold_pickup_work (fieldIn : ℝ) :
    -(fieldIn * (fieldIn - fieldIn / 2)) = -(fieldIn ^ 2 / 2) := by
  ring

end OPH.MamenasVisser.FieldLoad
