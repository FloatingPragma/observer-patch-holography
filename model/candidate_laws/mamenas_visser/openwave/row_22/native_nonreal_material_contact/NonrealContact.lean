import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.NonrealContact

/-- The retained return of two signed swap projections has two real
pair-overlap terms and one ordered three-stock overlap. -/
noncomputable def returned (s t first second : ℝ) (cycle : ℂ) : ℂ :=
    ((1 / 4 : ℝ) : ℂ) *
      (1 + (s * first : ℝ) + (t * second : ℝ) + (s * t : ℝ) * cycle)

theorem signed_return (s t first second : ℝ) (cycle : ℂ) :
    (returned s t first second cycle).im = s * t * cycle.im / 4 := by
  simp [returned, Complex.mul_im, Complex.add_im]
  ring

/-- When the emitted line and the held data occupy orthogonal
material sectors, the only potentially nonreal term vanishes. -/
theorem opposite_sector_real (s t first second : ℝ) (data_standard standard_probe probe_data : ℂ)
    (orthogonal : probe_data = 0) :
    (returned s t first second (data_standard * standard_probe * probe_data)).im = 0 := by
  rw [signed_return, orthogonal]
  simp

/-- Reversing the contact order conjugates the cycle term, so the
two signed return quadratures are negatives in a matched reference. -/
theorem order_reversal (s t first second : ℝ) (cycle : ℂ) :
    (returned s t first second (star cycle)).im =
      -(returned s t first second cycle).im := by
  rw [signed_return, signed_return]
  simp
  ring

end OPH.MamenasVisser.NonrealContact
