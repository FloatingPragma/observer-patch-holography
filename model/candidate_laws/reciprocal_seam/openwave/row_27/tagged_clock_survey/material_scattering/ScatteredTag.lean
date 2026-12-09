import Mathlib

namespace OPH.ReciprocalSeam.ScatteredTag

/-- Sixth local-action derivative at zero for the far receiver's
    material contribution. The measured single-swap gain is 4/9. -/
noncomputable def sixth (f q : ℝ) : ℝ := (2/9) * (1 + ((4*(f+q+2))/9)^2)^2

/-- Second divided difference for the omitted, late and early launches. -/
noncomputable def tagComparison (f : ℝ) : ℝ :=
  ((sixth f (7/27) - sixth f (1/9)) / (7/27-1/9)
    - (sixth f (1/9) - sixth f 0) / (1/9)) / (7/27)

theorem three_launches (f : ℝ) :
    tagComparison f = 1024/19683 * f^2 + 352256/1594323 * f + 13883456/43046721 := by
  unfold tagComparison sixth
  ring

/-- The signed source weights have equal normalization and mean incident flux.
    The independently weighed preparation fixes the second flux moment. -/
theorem measured_source {n : ℕ} (d f : Fin n → ℝ) (E : ℝ)
    (norm : ∑ i, d i = 0) (mean : ∑ i, d i * f i = 0)
    (square : ∑ i, d i * (f i)^2 = 7/729 * E) :
    ∑ i, d i * tagComparison (f i) = 7168/14348907 * E := by
  calc
    _ = ∑ i, (1024/19683 * (d i * (f i)^2) + 352256/1594323 * (d i * f i)
              + 13883456/43046721 * d i) := by
      apply Finset.sum_congr rfl
      intro i _
      rw [three_launches]
      ring
    _ = _ := by
      simp only [Finset.sum_add_distrib, ← Finset.mul_sum, norm, mean, square]
      ring

end OPH.ReciprocalSeam.ScatteredTag
