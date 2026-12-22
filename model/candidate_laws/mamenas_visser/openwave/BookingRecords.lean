import Mathlib

namespace OPH.MamenasVisser.BookingRecords

/-- Marginalizing any complete parent meter leaves just the receiver mixture over
the common booking word. The source may have a different response on every word. -/
theorem receiver_marginal {P W : Type*} [Fintype P] [Fintype W]
    (weight far : W → ℝ) (parent : W → P → ℝ)
    (complete : ∀ w, ∑ p, parent w p = 1) :
    ∑ p, ∑ w, (weight w * far w) * parent w p = ∑ w, weight w * far w := by
  rw [Finset.sum_comm]
  simp_rw [← Finset.mul_sum, complete, mul_one]

/-- On an antipodal gateway both seam terms vanish before exponentiation. -/
theorem antipodal_terms {R : Type*} [Ring R] (d : R) :
    d + -d = 0 ∧ d * (-d) - (-d) * d = 0 := by simp

/-- Conditional receiver means can include any later processing on its side of
a single binary crossing. Every two-input, two-output response minor vanishes. -/
def mean (p held turned : ℝ) : ℝ := (1 - p) * held + p * turned

theorem one_bit_minor (p q r s x₀ x₁ y₀ y₁ : ℝ) :
    (mean p x₀ x₁ - mean q x₀ x₁) * (mean r y₀ y₁ - mean s y₀ y₁) -
    (mean r x₀ x₁ - mean s x₀ x₁) * (mean p y₀ y₁ - mean q y₀ y₁) = 0 := by
  unfold mean
  ring

/-- Trace of the axial two-visit circuit once the translating section is supplied.
The two diagonal modes and the off-diagonal transport may be complex. -/
theorem two_visit_trace (a b c d : ℂ) :
    Matrix.trace ((!![a, 0; 0, b] : Matrix (Fin 2) (Fin 2) ℂ) *
      !![c, d; d, c] * !![a, 0; 0, b]) = (a^2 + b^2) * c := by
  simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]
  ring

end OPH.MamenasVisser.BookingRecords
