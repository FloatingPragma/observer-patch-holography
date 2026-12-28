import Screen.ExteriorSelection

/-! Four reduced rates on independently enrolled matter channels. The common
positive factor in the two right rates has been cancelled. The charge, colour
and weak columns below come from the declared one-cell exterior roster. -/

namespace OPH.LeptonRate

open OPH.ExteriorSelection

/-- In the ten nontrivial exterior blocks the two lepton-selecting squared
ratios are exact discriminants on weak singlets. -/
theorem singlet_ratios : ∀ h l : Fin 10, weakDim h = 1 → weakDim l = 1 →
    ((charge h ^ 2 = 9 * charge l ^ 2 ↔ |charge h| = 6 ∧ |charge l| = 2) ∧
     (4 * charge h ^ 2 = 9 * charge l ^ 2 ↔ |charge h| = 6 ∧ |charge l| = 4)) := by
  decide +kernel

/-- A scalar-linked lower doublet member with the selected right magnitude
has one pair of exterior blocks. Both are colourless and both have Q=-1. -/
theorem negative_lower : ∀ left right : Fin 10,
    weakDim left = 2 → weakDim right = 1 → |charge right| = 6 →
    charge right = charge left - 3 →
    left = 9 ∧ right = 7 ∧ colorDim left = 1 ∧ colorDim right = 1 ∧
    charge left = -3 ∧ charge right = -6 := by decide +kernel

/-- On each scalar-linked nonzero row, the oriented right weight has one of
three positive values, for either orientation of the weak component. -/
theorem oriented_weights : ∀ left right : Fin 10, weakDim left = 2 → weakDim right = 1 →
    (charge right = charge left + 3 → charge right ∈ ([2, 4, 6] : List ℤ)) ∧
    (charge right = charge left - 3 → -charge right ∈ ([2, 4, 6] : List ℤ)) := by
  decide +kernel

/-- Mean and second moment envelopes for an arbitrary mixture on that roster.
The last two bounds are the inputs to the lepton population estimate. -/
theorem moments {p₂ p₄ p₆ μ v : ℝ} (h₂ : 0 ≤ p₂) (h₄ : 0 ≤ p₄) (h₆ : 0 ≤ p₆)
    (norm : p₂ + p₄ + p₆ = 1) (mean : μ = 2*p₂ + 4*p₄ + 6*p₆)
    (second : v = 4*p₂ + 16*p₄ + 36*p₆) :
    6*μ-8 ≤ v ∧ 10*μ-24 ≤ v ∧ v ≤ 8*μ-12 ∧ 4 ≤ v ∧ v ≤ 16 + 20*p₆ := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- A second-moment ratio above 5/4 gives a strict, quantitative mean gap.
Unequal means allow elimination of the common interference in the rate test. -/
theorem mean_gap {μH μL vH vL : ℝ} (high : vH ≤ 8*μH-12)
    (low₁ : 6*μL-8 ≤ vL) (low₂ : 10*μL-24 ≤ vL) :
    vH - (5/4)*vL ≤ 8*(μH-μL) := by
  by_cases h : μL ≤ 4 <;> linarith

/-- `x` is a measured lower bound on the high-to-low right-rate ratio. -/
theorem lepton_population {x vH vL p₆ : ℝ} (hx : 0 ≤ x) (ratio : x*vL ≤ vH)
    (high : vH ≤ 16 + 20*p₆) (low : 4 ≤ vL) : (x-4)/5 ≤ p₆ := by
  linarith [mul_le_mul_of_nonneg_left low hx]

/-- The largest possible ratio forces both second moments to their extremes
and the high channel onto the lepton magnitude even for impure probes. -/
theorem extremal_ratio {vH vL p₆ : ℝ} (high : vH ≤ 16 + 20*p₆) (low : 4 ≤ vL)
    (population : p₆ ≤ 1) (ratio : vH = 9*vL) : vH = 36 ∧ vL = 4 ∧ p₆ = 1 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

end OPH.LeptonRate
