import LightSignalAdequacySurface

namespace OPH.MamenasVisser.MaxwellMode

open OPH.LightSignalAdequacySurface OPH.SeamCurrentFreePhotonLift

/-- The OPH selected oscillator itself has zero homogeneous acceleration
at the zero spatial covector, for every initial field and velocity. -/
theorem homogeneous_acceleration (D : LightSignalPremiseData) (state : PhotonModeState) :
    (D.modeDynamics 0 (D.modeDynamics 0 state)).1 = 0 := by
  simpa only [D.physicalFrequency_zero_mode, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, zero_smul, add_zero] using D.transverse_wave_second_order 0 state

/-- Equal-time samples of either linear quadrature of a zero-acceleration
field eliminate its unknown initial amplitude and velocity. -/
theorem affine_three_samples (start velocity t step : ℂ) :
    (start+(t+2*step)*velocity)-2*(start+(t+step)*velocity)+(start+t*velocity)=0 := by ring

/-- Counts distinguish a finite unitary mode from an affine zero mode
without an energy conversion or a source-normalization choice. -/
theorem three_samples_phasor (amplitude multiplier : ℂ) :
    multiplier^2*amplitude-2*multiplier*amplitude+amplitude =
      (multiplier-1)^2*amplitude := by ring

end OPH.MamenasVisser.MaxwellMode

