import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.SectorOrientationBridge

/-- The imaginary marker coherence from two paths equals their real
orbital determinant times the imaginary neutral-path overlap. -/
theorem two_path_signed (a b : ℂ) (u v r s : ℝ) :
    (((u : ℂ) * a + (v : ℂ) * b) *
      star ((r : ℂ) * a + (s : ℂ) * b)).im =
      (u * s - v * r) * (a * star b).im := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

/-- A copied route adds its two populations, and a single real marked
direction on each copied record carries no signed circular component. -/
theorem copied_routes_zero (a b : ℂ) (u v r s : ℝ) :
    (((u : ℂ) * a) * star ((r : ℂ) * a) +
      ((v : ℂ) * b) * star ((s : ℂ) * b)).im = 0 := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

/-- A common scalar phase on the source cannot change its terminal
polarization probabilities. -/
theorem scalar_does_not_change_probe (phase wave : ℂ)
    (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * wave) = Complex.normSq wave := by
  rw [Complex.normSq_mul, unit, one_mul]

end OPH.MamenasVisser.SectorOrientationBridge
