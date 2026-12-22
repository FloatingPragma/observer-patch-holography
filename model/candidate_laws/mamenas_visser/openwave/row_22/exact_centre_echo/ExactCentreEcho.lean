import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.ExactCentreEcho

/-- If an amplitude divided by its conjugate is a signed primitive cubic
root, its real and imaginary parts satisfy a linear identity. Here s is
the signed square root of three in the calibrated root. -/
theorem cubic_requires_signed_residual_zero (x y s : ℝ)
    (same : (⟨x, y⟩ : ℂ) = (⟨-(1 / 2), s / 2⟩ : ℂ) * star (⟨x, y⟩ : ℂ)) :
    y - s * x = 0 := by
  have h := congrArg Complex.im same
  simp [Complex.mul_im] at h
  linarith

/-- Real middle-rung factors do not affect the test on a supported
zero-debit bin. -/
theorem nonzero_real_factors_cancel (x y s factor : ℝ) (nonzero : factor ≠ 0)
    (same : (⟨factor * x, factor * y⟩ : ℂ) =
      (⟨-(1 / 2), s / 2⟩ : ℂ) * star (⟨factor * x, factor * y⟩ : ℂ)) :
    y - s * x = 0 := by
  have h := cubic_requires_signed_residual_zero (factor * x) (factor * y) s same
  have z : factor * (y - s * x) = 0 := by
    linear_combination h
  exact (mul_eq_zero.mp z).resolve_left nonzero

/-- A directed interval wholly on one side of zero excludes the
expected cubic equality at its exact enclosed value. -/
theorem directed_interval_excludes (lower value upper : ℝ)
    (lo : lower ≤ value) (hi : value ≤ upper) (off : 0 < lower ∨ upper < 0) :
    value ≠ 0 := by
  rcases off with positive | negative <;> linarith

end OPH.MamenasVisser.ExactCentreEcho
