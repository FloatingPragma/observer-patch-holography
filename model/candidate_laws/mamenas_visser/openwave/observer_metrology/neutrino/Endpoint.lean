import Mathlib

namespace OPH.MamenasVisser.Endpoint

open scoped BigOperators

/-- A finite measurement of the charged side with the escaping orthogonal
mass channel unobserved supplies the mixture of its pass probabilities.
Summing complete, equally sampled flavour rows removes the unitary mixing. -/
theorem pooled {ι κ : Type*} [Fintype ι] [Fintype κ]
    (w : ι → κ → ℝ) (pass : κ → ℝ) (complete : ∀ i, ∑ a, w a i = 1) :
    ∑ a, ∑ i, w a i * pass i = ∑ i, pass i := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_mul, complete, one_mul]

/-- A common squared-mass offset survives in every normalized
charged-side effective squared mass. -/
theorem common_offset {ι : Type*} [Fintype ι] (w massSq : ι → ℝ)
    (c : ℝ) (h : ∑ i, w i = 1) :
    ∑ i, w i * (massSq i + c) = (∑ i, w i * massSq i) + c := by
  simp_rw [mul_add]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, h, one_mul]

/-- A difference-only oscillation phase sees identical inputs under the same offset. -/
theorem oscillation_offset (i j s : ℝ) : (j+s)-(i+s)=j-i := by ring

end OPH.MamenasVisser.Endpoint
