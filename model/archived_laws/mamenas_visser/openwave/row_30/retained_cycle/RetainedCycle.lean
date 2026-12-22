import OPHScreen.ClockedMatterWaveRecords

namespace OPH.MamenasVisser.RetainedCycle

/-- A completed pair of alternating sharp comparisons averages neighboring
dimer amplitudes twice. A spatial harmonic therefore returns this real factor. -/
theorem stencil_factor {left centre right q : ℝ}
    (h : left + right = 2 * Real.cos q * centre) :
    (left + 2 * centre + right) / 4 = ((1 + Real.cos q) / 2) * centre := by
  linarith

theorem factor_eq_square (q : ℝ) :
    (1 + Real.cos q) / 2 = Real.cos (q/2) ^ 2 := by
  have double := Real.cos_two_mul (q / 2)
  rw [show 2*(q/2) = q by ring] at double
  linarith

/-- The two consecutive return contrasts exclude every single real temporal
frequency on a partially attenuating Fourier band, even if its conjugate is
equally populated and the first imaginary quadrature consequently vanishes. -/
theorem no_undamped_frequency {r : ℝ} (lo : 0 ≤ r) (hi : r < 1) :
    ¬ ∃ E : ℝ, Real.cos E = r ∧ Real.cos (2 * E) = r^2 := by
  rintro ⟨E, first, second⟩
  rw [Real.cos_two_mul, first] at second
  have pos := mul_pos (sub_pos.mpr hi) (show (0 : ℝ) < 1 + r by linarith)
  nlinarith

/-- For a dark spatial winding, conditioning the detector on its mark would
have a zero denominator after the first complete period. -/
theorem dark_mark (n : ℕ) (positive : 0 < n) : (0 : ℝ) ^ n = 0 :=
  zero_pow (Nat.ne_of_gt positive)

end OPH.MamenasVisser.RetainedCycle
