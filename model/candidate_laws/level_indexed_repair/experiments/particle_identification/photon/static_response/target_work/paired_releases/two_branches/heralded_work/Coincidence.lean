import Mathlib.Tactic

namespace OPH.Coincidence

open Finset
variable {I : Type*} [Fintype I]

/-- Finite mixtures of conditionally independent counters whose response
probabilities rise together have nonnegative coincidence covariance. -/
theorem shared_intensity (w a b : I → ℝ) (positive : ∀ i, 0 ≤ w i)
    (total : ∑ i, w i = 1)
    (together : ∀ i j, 0 ≤ (a i-a j)*(b i-b j)) :
    (∑ i, w i*a i)*(∑ i, w i*b i) ≤ ∑ i, w i*(a i*b i) := by
  let A := ∑ i, w i*a i
  let B := ∑ i, w i*b i
  let C := ∑ i, w i*(a i*b i)
  have layer (i : I) :
      0 ≤ a i*b i-a i*B-b i*A+C := by
    have h : 0 ≤ ∑ j, w j*((a i-a j)*(b i-b j)) :=
      sum_nonneg fun j _ => mul_nonneg (positive j) (together i j)
    calc
      0 ≤ ∑ j, w j*((a i-a j)*(b i-b j)) := h
      _ = ∑ j, (a i*b i*w j-a i*(w j*b j)-b i*(w j*a j)+w j*(a j*b j)) := by
        apply sum_congr rfl
        intro j _
        ring
      _ = _ := by simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, total, mul_one, A, B, C]
  have combined : 0 ≤ C-B*A-A*B+C := by
    calc
      0 ≤ ∑ i, w i*(a i*b i-a i*B-b i*A+C) :=
        sum_nonneg fun i _ => mul_nonneg (positive i) (layer i)
      _ = ∑ i, (w i*(a i*b i)-B*(w i*a i)-A*(w i*b i)+C*w i) := by
        apply sum_congr rfl
        intro i _
        ring
      _ = _ := by simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, total, mul_one, A, B, C]
  change A*B ≤ C
  nlinarith only [combined]

end OPH.Coincidence
