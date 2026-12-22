import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open scoped BigOperators

namespace OPH.MamenasVisser.OrbitalLine

/-- Rodrigues' real orbital overlap vanishes on the chosen calibrated cone. -/
theorem orthogonal_returns (c axialSq : ℝ) (h : (1-c)*axialSq = -c) :
    c + (1-c)*axialSq = 0 := by linarith

/-- The sector-blind orbital effect, on a pump which preserves both weights. -/
theorem read_sector_weight (w₀ w₁ p₀ p₁ : ℝ) (h₀ : p₀ = 0) (h₁ : p₁ = 1) :
    w₀*p₀ + w₁*p₁ = w₁ := by simp [h₀, h₁]

/-- Any conserved single-mark distribution keeps the optical guarantee,
independently of which port the dynamics deposits the mark at. Zero-support
locations need no readout premise. A port may have been selected coherently;
w records the distribution of the joint commuting terminal measurement. -/
theorem transported_read_lower {ι : Type*} [Fintype ι] [DecidableEq ι]
    (w response : ι → ℝ) (bound : ℝ)
    (hw : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 1)
    (hread : ∀ i, w i ≠ 0 → bound ≤ response i) :
    bound ≤ ∑ i, w i * response i := by
  calc
    bound = (∑ i, w i) * bound := by rw [norm, one_mul]
    _ = ∑ i, w i * bound := Finset.sum_mul ..
    _ ≤ ∑ i, w i * response i := by
      apply Finset.sum_le_sum
      intro i _
      by_cases h : w i = 0
      · simp [h]
      · exact mul_le_mul_of_nonneg_left (hread i h) (hw i)

end OPH.MamenasVisser.OrbitalLine
