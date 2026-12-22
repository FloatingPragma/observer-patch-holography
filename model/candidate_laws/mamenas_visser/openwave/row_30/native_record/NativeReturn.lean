import OPHScreen.ClockedMatterWaveRecords

namespace OPH.MamenasVisser.NativeReturn

/-- The full released wave's branch contrast has one calibrated gain common to
both quadratures. Scaling it out gives the finite traced recurrence. -/
theorem measured_recurrence {p c n gain m r : ℝ} (hg : gain ≠ 0)
    (h : gain*n + gain*p = 2*gain*(m*r)*c) :
    n+p=2*(m*r)*c := by
  apply (mul_left_cancel₀ hg)
  linear_combination h

/-- The two actual rail transfers and the native rest turn give this
one-period product. Apply OPH's existing observer phase-shell theorem. -/
theorem observed_shell {E g q : ℝ}
    (h : Real.cos E = Real.cos g * Real.cos q) :
    Real.sin (E/2)^2 = Real.sin (g/2)^2 + Real.cos g * Real.sin (q/2)^2 := by
  have h' : Real.cos E = Real.cos (Real.pi/2) * Real.cos (Real.pi/2-g)
      + Real.sin (Real.pi/2) * Real.sin (Real.pi/2-g) * Real.cos q := by
    simpa [Real.sin_sub, Real.sin_pi_div_two, Real.cos_pi_div_two] using h
  have hs := OPH.ClockedMatterWave.lattice_phase_shell h'
  rw [show (Real.pi/2-(Real.pi/2-g))/2=g/2 by ring] at hs
  simpa [Real.sin_sub, Real.sin_pi_div_two, Real.cos_pi_div_two] using hs

/-- Telescoping raw contrast and power for any finite count of certified ticks. -/
theorem raw_gain {w : ℝ} (t : ℕ) :
    (w/4)^t = w^t / 4^t ∧ (w/16)^t = w^t / 16^t := by
  exact ⟨div_pow .., div_pow ..⟩

/-- A record that discloses the address destroys the coherent contrast;
the one- and two-stop zero returns then contradict every single phase. -/
theorem zero_stops_incompatible {p : ℝ} (h1 : Real.cos p = 0) :
    Real.cos (2*p) ≠ 0 := by
  rw [Real.cos_two_mul, h1]
  norm_num

end OPH.MamenasVisser.NativeReturn
