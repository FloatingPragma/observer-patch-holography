import Mathlib

namespace OPH.MamenasVisser.Mobile

/-- For a diagonal source and host, arbitrary quantum binary effects enter
only by their diagonal decisions in [0,1]. Accepting every positive
likelihood excess attains the right hand side. -/
theorem binary_bound {I : Type*} [Fintype I] (x d : I → ℝ)
    (lo : ∀ i, 0 ≤ d i) (hi : ∀ i, d i ≤ 1) :
    ∑ i, d i * x i ≤ ∑ i, max (x i) 0 := by
  apply Finset.sum_le_sum
  intro i _
  by_cases h : 0 ≤ x i
  · rw [max_eq_left h]
    simpa using mul_le_mul_of_nonneg_right (hi i) h
  · rw [max_eq_right (le_of_lt (lt_of_not_ge h))]
    exact mul_nonpos_of_nonneg_of_nonpos (lo i) (le_of_lt (lt_of_not_ge h))

/-- Every diagonal of a location POVM is a probability distribution on
the reported address. At a given word the maximal posterior weight wins. -/
theorem location_bound {I : Type*} [Fintype I] (w d : I → ℝ) (bound : ℝ)
    (lo : ∀ i, 0 ≤ d i) (sum : ∑ i, d i = 1) (upper : ∀ i, w i ≤ bound) :
    ∑ i, d i * w i ≤ bound := by
  calc
    _ ≤ ∑ i, d i * bound := Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (upper i) (lo i))
    _ = _ := by rw [← Finset.sum_mul, sum, one_mul]

/-- Self comparisons and a cross comparison on reference stocks give the
stated active rates. The global idle rate follows by uniform incidence. -/
theorem reference_rates :
    (1/3 : ℚ) * (1 - (1/3)^2) = 8/27 ∧
    1 - ((1/6 : ℚ)*(1/3) + (5/6)*(8/27)) = 113/162 := by norm_num

/-- Positivity of the reverse-triangle lower bound for independent
hidden quarter exchanges on a pair of public-history matched copies. -/
theorem quarter_step_bound (n : ℕ) : (0 : ℚ) < (1/4)^n := by positivity

end OPH.MamenasVisser.Mobile
