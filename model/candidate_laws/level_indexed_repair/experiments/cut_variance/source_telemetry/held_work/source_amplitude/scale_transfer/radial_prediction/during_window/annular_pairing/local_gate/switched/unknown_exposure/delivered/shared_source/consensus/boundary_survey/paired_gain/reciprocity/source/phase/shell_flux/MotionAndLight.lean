import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Weak, cold, ordinary gravity. The optical response assumes spherical shells
or a uniform average over viewing directions. Both observations use the same
independently measured aperture. The projection factors are positive and
decrease as an exterior shell is moved farther away at fixed aperture.
The mass, optical and dynamical calibrations are physical premises. -/

namespace OPH.ShellFlux

/-- Spread preparation minus the compact preparation, in units of mass:
π b² times the change in the excess surface density inferred from shear. -/
def optics (inner compact outer₁ outer₂ Lc L₁ L₂ : ℝ) :=
  inner + compact * Lc - outer₁ * L₁ - outer₂ * L₂

/-- Account for a possible mismatch of total ordinary masses, and independent
absolute errors in the normalized lens reading and the normalized motion
reading b² Δg/G. In a spherical average the ideal motion contrast is precisely
the mass newly inside the aperture. No equality of individual masses is used. -/
theorem joint_lower_bound
    (inner compact outer₁ outer₂ Lc L₁ L₂ lens motion eMass eLens eMotion : ℝ)
    (hLc : 0 ≤ Lc)
    (hMass : |compact - (inner + outer₁ + outer₂)| ≤ eMass)
    (hLens : |lens - optics inner compact outer₁ outer₂ Lc L₁ L₂| ≤ eLens)
    (hMotion : |motion - inner| ≤ eMotion) :
    (inner - eMass) * Lc + outer₁ * (Lc - L₁) + outer₂ * (Lc - L₂)
      - eLens - eMotion ≤ lens - motion := by
  have h := mul_le_mul_of_nonneg_right (abs_le.mp hMass).1 hLc
  have hl := (abs_le.mp hLens).1
  have hm := (abs_le.mp hMotion).2
  unfold optics at hl
  linarith only [h, hl, hm]

/-- A weaker exact mass calibration already fixes the sign: the compact
source need only be at least as massive as the two outer sources together. -/
theorem strict_excess (inner compact outer₁ outer₂ Lc L₁ L₂ : ℝ)
    (hLc : 0 ≤ Lc) (hCompact : outer₁ + outer₂ ≤ compact)
    (h₁ : 0 < outer₁) (h₂ : 0 ≤ outer₂) (hL₁ : L₁ < Lc) (hL₂ : L₂ ≤ Lc) :
    inner < optics inner compact outer₁ outer₂ Lc L₁ L₂ := by
  have hc := mul_le_mul_of_nonneg_right hCompact hLc
  have hp := mul_pos h₁ (sub_pos.mpr hL₁)
  have hn := mul_nonneg h₂ (sub_nonneg.mpr hL₂)
  unfold optics
  linarith only [hc, hp, hn]

assert_no_sorry joint_lower_bound
assert_no_sorry strict_excess

end OPH.ShellFlux
