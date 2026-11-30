import Geometry.PortChargeMinimalCoupling

/-! Finite consequences of per-crossing work on one retained marked arrival. -/

namespace XHopReciprocity

open OPH.DiscreteCoulombGreen OPH.ScaledMaxwellStability OPH.PortChargeMinimalCoupling

/-- In four successive sharp readings of a three-line clock, one reading
must fail to decrease. Strictly paying for three positive crossings
would require four distinct ordered clock readings. -/
theorem one_not_decreasing (a b c d : Fin 3) :
    (a : ℕ) ≤ b ∨ (b : ℕ) ≤ c ∨ (c : ℕ) ≤ d := by
  have ha := a.isLt
  have hb := b.isLt
  have hc := c.isLt
  have hd := d.isLt
  omega

/-- A positive clock-to-field unit map cannot remove the deficit.
`energy` is any ordered assignment of the three material levels, so this
also permits a strictly increasing nonlinear assignment to those levels. -/
theorem deficit_at_least_smallest_field_gain (a b c d : Fin 3)
    (energy : Fin 3 → ℝ) (ordered : Monotone energy)
    (scale minimum work₁ work₂ work₃ : ℝ) (positive : 0 ≤ scale)
    (gain₁ : minimum ≤ work₁) (gain₂ : minimum ≤ work₂) (gain₃ : minimum ≤ work₃) :
    minimum ≤ work₁ - scale * (energy a - energy b) ∨
      minimum ≤ work₂ - scale * (energy b - energy c) ∨
        minimum ≤ work₃ - scale * (energy c - energy d) := by
  rcases one_not_decreasing a b c d with hab | hbc | hcd
  · left
    have h := mul_nonpos_of_nonneg_of_nonpos positive (sub_nonpos.mpr (ordered hab))
    linarith
  · right; left
    have h := mul_nonpos_of_nonneg_of_nonpos positive (sub_nonpos.mpr (ordered hbc))
    linarith
  · right; right
    have h := mul_nonpos_of_nonneg_of_nonpos positive (sub_nonpos.mpr (ordered hcd))
    linarith

/-- If the two readings of the carried store differ by the work measured
at the marked crossing, the before and after joint readings agree. -/
theorem supplied_hop_preserves_joint_energy (q h : ℝ) (hh : h ≠ 0)
    (A : ℕ → Fin 30 → ℝ) (φ : ℕ → Fin 12 → ℝ) (γ : HoppingPath)
    (hAmp : AmpereEvolutionScaled h A φ (hoppingCurrent q h γ))
    (n : ℕ) (before after : ℝ)
    (paid : before - after =
      (q / 2) * realSeamInner
        (electricFieldScaled h A φ n + electricFieldScaled h A φ (n + 1))
        (hopIndicator (γ.port n) (γ.port (n + 1)))) :
    fieldEnergyScaled h A φ n + before =
      fieldEnergyScaled h A φ (n + 1) + after := by
  rw [hopping_work_energy q h hh A φ γ hAmp n]
  linarith

end XHopReciprocity
