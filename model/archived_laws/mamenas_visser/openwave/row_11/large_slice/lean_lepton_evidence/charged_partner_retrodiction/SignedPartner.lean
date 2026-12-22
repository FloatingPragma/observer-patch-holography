import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.SignedPartner

/-- Shared sign frequencies are unchanged under reversal of both
independently calibrated clock signs. -/
theorem reverse_both (a b : ℝ) :
    Real.cos (-a - -b) = Real.cos (a - b) := by
  have h : -a - -b = -(a - b) := by ring
  rw [h, Real.cos_neg]

theorem stationary_probe (b : ℝ) : Real.cos (0 - b) = Real.cos (0 - -b) := by
  simp

/-- Orthogonal output clock lines turn a diagonal retained word into
a population-weighted probability. Relative phases are absent from
this entire sign and charge law. -/
theorem diagonal_word {ι : Type*} (I : Finset ι) (k u : ι → ℂ) :
    ∑ i ∈ I, Complex.normSq (k i * u i) =
      ∑ i ∈ I, Complex.normSq (k i) * Complex.normSq (u i) := by
  apply Finset.sum_congr rfl
  intro i _
  exact Complex.normSq_mul _ _

end OPH.MamenasVisser.SignedPartner
