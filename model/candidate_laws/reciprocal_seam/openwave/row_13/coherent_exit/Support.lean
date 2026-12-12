import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A detector block with symmetric nonnegative adjacency A. The replay
provides the finite support and checks Av ≤ b v with positive integers.
Here x i is the square root of the probability divided by v i. -/
namespace ReciprocalSeam.CoherentExit

theorem score_bound {ι : Type} [Fintype ι] (A : ι → ι → ℝ) (v x : ι → ℝ)
    (b : ℝ) (symm : ∀ i j, A i j = A j i) (nonneg : ∀ i j, 0 ≤ A i j)
    (pos : ∀ i, 0 < v i) (certificate : ∀ i, ∑ j, A i j * v j ≤ b * v i) :
    ∑ i, ∑ j, A i j * (v i * x i) * (v j * x j) ≤ b * ∑ i, (v i * x i)^2 := by
  let c (i j : ι) := (v i * x i ^ 2) * (A i j * v j)
  have row (i : ι) : ∑ j, c i j ≤ b * (v i * x i)^2 := by
    calc
      _ = (v i * x i ^ 2) * ∑ j, A i j * v j := by simp only [c, Finset.mul_sum]
      _ ≤ (v i * x i ^ 2) * (b * v i) :=
        mul_le_mul_of_nonneg_left (certificate i) (mul_nonneg (pos i).le (sq_nonneg _))
      _ = _ := by ring
  have edge (i j : ι) : 2 * (A i j * (v i * x i) * (v j * x j)) ≤ c i j + c j i := by
    have h := mul_nonneg (mul_nonneg (mul_nonneg (nonneg i j) (pos i).le)
      (pos j).le) (sq_nonneg (x i - x j))
    dsimp [c]
    rw [symm j i]
    linarith
  have bound : ∑ i, ∑ j, c i j ≤ b * ∑ i, (v i * x i)^2 := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum (fun i _ => row i)
  have h : 2 * (∑ i, ∑ j, A i j * (v i * x i) * (v j * x j)) ≤
      (∑ i, ∑ j, c i j) + ∑ j, ∑ i, c i j := by
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
    exact Finset.sum_le_sum (fun j _ => edge i j)
  have eq : (∑ j, ∑ i, c i j) = ∑ i, ∑ j, c i j := Finset.sum_comm
  linarith

end ReciprocalSeam.CoherentExit
