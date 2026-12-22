import Mathlib

namespace OPH.MamenasVisser.SourceBranch

/-- An occupied-material scalar does not change the energy excess of
    the actual emitted internal mode over its unchanged-sector host. -/
theorem host_relative_offset (offset emitted host : ℝ) :
    (offset+emitted)-(offset+host)=emitted-host := by ring

/-- The matched axial host fixes zero clock-generator excess and the upper
    native mode fixes a positive excess without taking an absolute value. -/
theorem axial_upper_excess (gap : ℝ) (positive : 0<gap) :
    (gap-(0:ℝ))=gap ∧ 0<gap-(0:ℝ) := by
  constructor
  · simp
  · simpa only [sub_zero] using positive

/-- Two endpoint readings of the same generator account for the source
    loss and receiving gain on the successful transfer event. -/
theorem same_source_balance (host excited : ℝ) :
    excited+host=host+excited ∧ (excited-host)=(excited-host) := by
  constructor
  · ring
  · rfl

/-- Once the same excitation's positive physical four-momentum has this
    energy and mass shell, its measured energy cap is a mass cap. -/
theorem same_excitation_mass_cap {mass energy pSquared upper : ℝ}
    (hm : 0 ≤ mass) (he : 0 ≤ energy) (hp : 0 ≤ pSquared)
    (shell : mass^2 = energy^2-pSquared) (measured : energy ≤ upper) : mass ≤ upper := by
  apply le_trans _ measured
  by_contra! h
  have hs := (sq_lt_sq₀ he hm).mpr h
  linarith

/-- A positive lower bound for the actual observer-clock duration turns
    the same source's phase bound into an energy/frequency upper bound. -/
theorem clock_ratio_upper {phase phaseUpper duration durationLower : ℝ}
    (hp : 0 ≤ phase) (hphase : phase ≤ phaseUpper)
    (hd : 0 < durationLower) (ht : durationLower ≤ duration) :
    phase/duration ≤ phaseUpper/durationLower := by
  exact div_le_div₀ (le_trans hp hphase) hphase hd ht

end OPH.MamenasVisser.SourceBranch
