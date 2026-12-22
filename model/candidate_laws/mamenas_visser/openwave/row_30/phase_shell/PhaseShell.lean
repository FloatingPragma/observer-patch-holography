import OPHScreen.ClockedMatterWaveRecords
import OPHScreen.WallDispersionRecords

namespace OPH.MamenasVisser.PhaseShell

/-- The actual two-visit Mamenas–Visser guide on its registered axial section has
this trace. Its material angles are a concrete special case of the finite OPH theorem. -/
theorem guided_phase_shell {E g q : ℝ}
    (readout : Real.cos (2*E) = Real.cos (2*g) * Real.cos (2*q)) :
    Real.sin E ^ 2 = Real.sin g ^ 2 + Real.cos (2*g) * Real.sin q ^ 2 := by
  have arg : Real.cos (2*E) =
      Real.cos (Real.pi/2) * Real.cos (Real.pi/2-2*g) +
      Real.sin (Real.pi/2) * Real.sin (Real.pi/2-2*g) * Real.cos (2*q) := by
    simpa [Real.sin_sub, Real.cos_pi_div_two, Real.sin_pi_div_two] using readout
  have shell := OPH.ClockedMatterWave.lattice_phase_shell arg
  rw [show 2*E/2=E by ring, show 2*q/2=q by ring,
      show (Real.pi/2-(Real.pi/2-2*g))/2=g by ring] at shell
  simpa [Real.sin_sub, Real.sin_pi_div_two, Real.cos_pi_div_two] using shell

/-- If the source leaves frequency fixed between any two resolved spatial
readings, *every* common intercept forces the kinetic coefficient to vanish. -/
theorem onsite_requires_zero {y gap speed x1 x2 : ℝ}
    (hx : x1 ≠ x2) (h1 : y=gap+speed*x1) (h2 : y=gap+speed*x2) : speed=0 := by
  have : speed*(x1-x2)=0 := by nlinarith [h1,h2]
  exact (mul_eq_zero.mp this).resolve_right (sub_ne_zero.mpr hx)

/-- One usable bound on the coefficient comes directly from the existing
two-box theorem, independently of the unknown common intercept. -/
theorem receiver_upper {a b : OPH.WallDispersion.RecordBox} {gap speed : ℝ}
    (hs : 0 ≤ speed) (ha : a.Fits gap speed) (hb : b.Fits gap speed)
    (sep : a.waveHigh < b.waveLow) :
    speed ≤ (b.frequencyHigh - a.frequencyLow) / (b.waveLow-a.waveHigh) := by
  exact (le_div_iff₀ (sub_pos.mpr sep)).2 (OPH.WallDispersion.RecordBox.secants hs ha hb).2

end OPH.MamenasVisser.PhaseShell

