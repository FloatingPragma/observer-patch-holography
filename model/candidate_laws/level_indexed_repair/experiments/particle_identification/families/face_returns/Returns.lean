import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.FaceReturns

/-- For three normalized roots, the unweighted second and third power sums
determine the monic cubic and independently predict the fourth power sum.
Interpreting a return reading as one of these sums requires a calibration. -/
theorem three_roots (x y z p₂ p₃ : ℝ) (normalized : x + y + z = 1)
    (second : x ^ 2 + y ^ 2 + z ^ 2 = p₂)
    (third : x ^ 3 + y ^ 3 + z ^ 3 = p₃) :
    x * y + y * z + z * x = (1 - p₂) / 2 ∧
    x * y * z = (1 - 3 * p₂ + 2 * p₃) / 6 ∧
    (∀ t : ℝ, (t - x) * (t - y) * (t - z) =
      t ^ 3 - t ^ 2 + (1 - p₂) / 2 * t - (1 - 3 * p₂ + 2 * p₃) / 6) ∧
    x ^ 4 + y ^ 4 + z ^ 4 = (1 - 6 * p₂ + 3 * p₂ ^ 2 + 8 * p₃) / 6 := by
  subst p₂ p₃
  rw [show z = 1 - x - y by linarith]
  exact ⟨by ring, by ring, fun t => by ring, by ring⟩

/-- Cauchy–Schwarz for any fixed finite positive spectral measure. The
weights include a common efficiency. Changing them between returns changes
the model and is outside the implication. -/
theorem moment_log_convex {ι : Type*} (channels : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ channels, 0 ≤ w i) (hx : ∀ i ∈ channels, 0 ≤ x i) (n : ℕ) :
    (∑ i ∈ channels, w i * x i ^ (n + 1)) ^ 2 ≤
      (∑ i ∈ channels, w i * x i ^ n) * ∑ i ∈ channels, w i * x i ^ (n + 2) := by
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hx i hi) _)
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hx i hi) _)
  · intro i _
    simp only [pow_succ]
    ring

/-- For a fixed Hermitian filter the squared return amplitudes at passages
2, 3 and 4 obey the same inequality even with negative eigenvalues. The
input and return projection must be onto the same vector, giving a common
nonnegative spectral weight for each real eigenvalue. -/
theorem hermitian_return_power {ι : Type*} (channels : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ channels, 0 ≤ w i) :
    ((∑ i ∈ channels, w i * x i ^ 3) ^ 2) ^ 2 ≤
      (∑ i ∈ channels, w i * x i ^ 2) ^ 2 * (∑ i ∈ channels, w i * x i ^ 4) ^ 2 := by
  have h : (∑ i ∈ channels, w i * x i ^ 3) ^ 2 ≤
      (∑ i ∈ channels, w i * x i ^ 2) * ∑ i ∈ channels, w i * x i ^ 4 := by
    apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul
    · exact fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
    · intro i hi
      exact mul_nonneg (hw i hi) (by positivity)
    · intro i _
      ring
  simpa only [mul_pow] using pow_le_pow_left₀ (sq_nonneg _) h 2

/-- Each corner's observed counts at passages 2, 3 and 4, over the same
729 openings, violate the positive-moment inequality. -/
theorem observed_return_gap : (20 : ℕ) ^ 2 > 54 * 6 := by decide

end OPH.FaceReturns
