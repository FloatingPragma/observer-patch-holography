import Mathlib

namespace OPH.MamenasVisser.RecoilParity

/-- A terminal polarimeter contributes the same complex scalar to both
    recombined modes on a given history. A conjugate pair of launched modes
    consequently gives opposite imaginary Ramsey contrasts on that history. -/
theorem analyzer_even_sine (c a b : ℂ) :
    ((star (c * a) * (c * b)).im +
      (star (c * star a) * (c * star b)).im) = 0 := by
  simp [Complex.mul_re, Complex.mul_im]
  ring

/-- Incoherent public-history probabilities preserve the vanishing even
    signal, also when a common event selects a sub-bank. -/
theorem sum_histories {ι : Type*} [Fintype ι] (p y y' : ι → ℝ)
    (h : ∀ i, y i + y' i = 0) :
    (∑ i, p i * y i) + (∑ i, p i * y' i) = 0 := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_eq_zero
  intro i _
  rw [← mul_add, h, mul_zero]

end OPH.MamenasVisser.RecoilParity
