import Mathlib

/-!
# Fidelity of two crossed reference pairs

In the four-dimensional Schmidt bases across (A,RA) and (B,RB), the
crossed Bell vector has four coefficients 1/2. The two contracted local
amplitudes are a conjugated and a permuted coordinate vector. Projection
onto the logical subspaces leaves their Euclidean norms at most one.
-/

namespace MamenasVisser.WholeExchange

open scoped ComplexInnerProductSpace BigOperators

theorem crossed_product (a b : EuclideanSpace ℂ (Fin 4))
    (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) :
    (‖⟪a, b⟫‖ / 2) ^ 2 ≤ (1 : ℝ) / 4 := by
  have hone : ‖⟪a, b⟫‖ ≤ 1 := calc
    ‖⟪a, b⟫‖ ≤ ‖a‖ * ‖b‖ := norm_inner_le_norm a b
    _ ≤ 1 * 1 := mul_le_mul ha hb (norm_nonneg _) (by norm_num)
    _ = 1 := by ring
  nlinarith [mul_nonneg (sub_nonneg.mpr hone) (show 0 ≤ 1 + ‖⟪a, b⟫‖ by positivity)]

theorem crossed_mixture {ι : Type*} [Fintype ι] (w q : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (h1 : ∑ i, w i = 1) (hq : ∀ i, q i ≤ 1 / 4) :
    ∑ i, w i * q i ≤ 1 / 4 := by
  calc
    ∑ i, w i * q i ≤ ∑ i, w i * (1 / 4) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hq i) (hw i)
    _ = 1 / 4 := by rw [← Finset.sum_mul, h1, one_mul]

end MamenasVisser.WholeExchange

