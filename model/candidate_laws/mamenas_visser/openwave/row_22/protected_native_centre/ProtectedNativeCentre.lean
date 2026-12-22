import Mathlib.Analysis.Complex.Basic

open scoped BigOperators

namespace OPH.MamenasVisser.ProtectedNativeCentre

/-- A real middle-rung reference yields a real overlap with every real
posted word, including a product of its ordered real blocks. -/
theorem real_word_return {R : Type*} [Fintype R] (w : R → R → ℝ) (v : R → ℝ) :
    (∑ i : R, (v i : ℂ) * (∑ j : R, (w i j : ℂ) * (v j : ℂ))).im = 0 := by
  simp [Complex.im_sum, Complex.mul_im]

/-- The imaginary quadrature alone lower-bounds disagreement with a
non-real scalar. A cubic centre has a nonzero imaginary quadrature. -/
theorem distance_from_nonreal_scalar (native expected : ℂ) (pureReal : native.im = 0) :
    expected.im ^ 2 ≤ Complex.normSq (native - expected) := by
  simp [Complex.normSq_apply, pureReal]
  nlinarith [sq_nonneg (native.re - expected.re)]

/-- The fixed third bypass sees a sensing-only factor whenever the
native real return of that calibrated rung is nonzero. -/
theorem bypass_signed_contrast (turn phase : ℂ) (pureReal : turn.im = 0) :
    (phase * turn).im = phase.im * turn.re := by
  simp [Complex.mul_im, pureReal]

/-- If both reference rails acquire an inverse phase, the resulting
three-arm amplitudes agree with a sensing-only phase up to a common
factor. Internal pair tests cannot certify both reference protections. -/
theorem double_reference_alias (sensing reference bypass phase inverse : ℂ)
    (cancel : inverse * phase = 1) :
    (sensing, inverse * reference, inverse * bypass) =
      (inverse * (phase * sensing), inverse * reference, inverse * bypass) := by
  rw [← mul_assoc inverse phase sensing, cancel, one_mul]

end OPH.MamenasVisser.ProtectedNativeCentre
