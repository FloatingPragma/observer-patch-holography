import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.StoredOpticalOutputs

/-- In one lab frame, use energy minus forward momentum, with c=1. Beam
spread and a mounting impulse can supply this component. D and R below
are gross radiant energies certified by independent calibrations. -/
theorem mounted_lower_bound
    {rest beam guide outD outR energyD energyR work final other upper : ℝ}
    (survives : 0 < final) (causal : 0 ≤ other)
    (payoutD : 4095 * work ≤ energyD) (payoutR : 4095 * work ≤ energyR)
    (bearingD : (17/13 : ℝ) * energyD ≤ outD)
    (bearingR : (17/13 : ℝ) * energyR ≤ outR)
    (budget : rest + beam + guide = outD + outR + other + final)
    (control : beam + guide ≤ upper) :
    10710 * work - upper < rest := by linarith

/-- A massive material support can exchange momentum 2p at unchanged energy.
The transverse momentum may also reverse, represented by its square.
The initial and final positive-energy mass-shell equations agree exactly. -/
theorem same_energy_support {energy mass p transverseSq : ℝ}
    (onShell : energy^2 = mass^2 + p^2 + transverseSq) :
    energy^2 = mass^2 + (-p)^2 + transverseSq ∧
      (energy - (-p)) - (energy - p) = 2*p := by
  constructor
  · simpa only [neg_sq] using onShell
  · ring

end OPH.StoredOpticalOutputs
