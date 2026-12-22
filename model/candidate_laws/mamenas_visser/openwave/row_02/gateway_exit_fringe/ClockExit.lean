import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ClockExit

/-- The fixed quadrature exit can be forecast from the three measured clock lines. -/
theorem from_clock_lines (p₀ p₁ p₂ admitted coupling : ℝ)
    (complete : p₀ + p₁ + p₂ = admitted) :
    (admitted + coupling * (p₂ - p₀)) / 2 =
      (admitted + coupling * ((p₁ + 2 * p₂) - admitted)) / 2 := by
  have difference : p₂ - p₀ = p₁ + 2 * p₂ - admitted := by linarith
  rw [difference]

/-- A balanced admitted-count contrast eliminates the centre and uses the half-transfer ledger. -/
theorem from_store_contrast (admitted₁ admitted₂ store₁ store₂ coupling : ℝ)
    (balanced : admitted₁ = admitted₂) :
    (admitted₁ + coupling * (2 * store₁ - admitted₁)) / 2 -
      (admitted₂ + coupling * (2 * store₂ - admitted₂)) / 2 =
        coupling * (store₁ - store₂) := by
  rw [balanced]
  ring

end OPH.MamenasVisser.ClockExit
