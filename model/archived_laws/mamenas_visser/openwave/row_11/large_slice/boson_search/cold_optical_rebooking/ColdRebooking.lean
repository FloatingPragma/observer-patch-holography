import Mathlib

namespace OPH.MamenasVisser.ColdOpticalRebooking

/-- The two cold receiving amplitudes distinguish both input columns when
the first one has a nonzero transmitted coefficient. -/
theorem cold_return_injective (sign : ℂ) (nonzero : sign ≠ 0) :
    Function.Injective
      (fun x : ℂ × ℂ => (sign * x.1 / 2 + x.2 / 4, x.2 / 2)) := by
  intro a b agree
  have h₂ := congrArg Prod.snd agree
  change a.2 / 2 = b.2 / 2 at h₂
  have second : a.2 = b.2 := by linear_combination 2 * h₂
  have h₁ := congrArg Prod.fst agree
  change sign * a.1 / 2 + a.2 / 4 = sign * b.1 / 2 + b.2 / 4 at h₁
  rw [second] at h₁
  have same : sign * a.1 / 2 = sign * b.1 / 2 := add_right_cancel h₁
  have first : sign * a.1 = sign * b.1 := by linear_combination 2 * same
  exact Prod.ext (mul_left_cancel₀ nonzero first) second

/-- A real two-location map multiplies the unnormalized signed phase
reading by its determinant. A rank-one branch contributes zero when its
count is pooled with arrivals on an independently retained branch. -/
theorem signed_phase_minor (a b : ℂ) (m n r s : ℝ) :
    ((starRingEnd ℂ) ((m : ℂ) * a + (n : ℂ) * b) *
      ((r : ℂ) * a + (s : ℂ) * b)).im =
      (m * s - n * r) * (((starRingEnd ℂ) a) * b).im := by
  simp only [Complex.mul_im, Complex.mul_re, Complex.add_im, Complex.add_re,
    Complex.ofReal_re, Complex.ofReal_im, Complex.conj_im, Complex.conj_re]
  ring

end OPH.MamenasVisser.ColdOpticalRebooking
