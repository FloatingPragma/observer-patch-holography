import DiscreteCoulombGreen
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XGaussEndpointRuler

open OPH OPH.DiscreteCoulombGreen OPH.SeamCurrentCarrierQuotient

/-- The longitudinal part of the measured signed seam displacement is
fixed by the observed load change, including when the routes differ. -/
def longitudinal (current : RationalSeamCurrent) : RationalSeamCurrent :=
  coulombField (rationalSeamBoundary current)

theorem same_arrival_same_longitudinal {first second : RationalSeamCurrent}
    (same : rationalSeamBoundary first = rationalSeamBoundary second) :
    longitudinal first = longitudinal second := by
  exact congrArg coulombField same

/-- When the cold source and cold destination have equal electric energy,
the static surplus is precisely the norm energy of the cycle at the
measured terminal field. -/
theorem electricity_recovers_cycle {load : RationalPortLoad}
    (neutral : rationalPortTotal load = 0) {before after : RationalSeamCurrent}
    (gauss : rationalSeamBoundary after = load)
    (sameColdEnergy : seamEnergy before = seamEnergy (coulombField load)) :
    (seamEnergy after - seamEnergy before) / 2 =
      seamEnergy (after - coulombField load) / 2 := by
  rw [sameColdEnergy, thomson_energy_decomposition load neutral after gauss]
  ring

/-- The jointly read staggered energy includes a two-time magnetic term.
The electric-only swap shell is off resonance exactly when it omits a
nonzero contribution. -/
theorem electricity_only_works_iff_magnetism_zero (electric magnetic : ℚ) :
    electric + magnetic = electric ↔ magnetic = 0 := by
  constructor
  · intro h
    linarith
  · intro h
    rw [h, add_zero]

/-- The full refund restores the paid store on any complete matched
route whose final cold field has the initial reference energy. -/
theorem full_refund_restores_store (start stop cold electric magnetic : ℚ)
    (paid : stop + (cold + electric + magnetic) = start + cold) :
    stop + (electric + magnetic) = start := by
  linarith

end OPH.MamenasVisser.XGaussEndpointRuler
