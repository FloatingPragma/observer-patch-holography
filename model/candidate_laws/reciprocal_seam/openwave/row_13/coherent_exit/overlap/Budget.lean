import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! A detector block with symmetric nonnegative adjacency A. The replay
provides the finite support and checks Av ≤ diag(b) v with positive integers.
Here x i is the square root of the probability divided by v i. -/
namespace ReciprocalSeam.Overlap

theorem diagonal_bound {ι : Type} [Fintype ι] (A : ι → ι → ℝ) (v x : ι → ℝ)
    (b : ι → ℝ) (symm : ∀ i j, A i j = A j i) (nonneg : ∀ i j, 0 ≤ A i j)
    (pos : ∀ i, 0 < v i) (certificate : ∀ i, ∑ j, A i j * v j ≤ b i * v i) :
    ∑ i, ∑ j, A i j * (v i * x i) * (v j * x j) ≤ ∑ i, b i * (v i * x i)^2 := by
  let c (i j : ι) := (v i * x i ^ 2) * (A i j * v j)
  have row (i : ι) : ∑ j, c i j ≤ b i * (v i * x i)^2 := by
    calc
      _ = (v i * x i ^ 2) * ∑ j, A i j * v j := by simp only [c, Finset.mul_sum]
      _ ≤ (v i * x i ^ 2) * (b i * v i) :=
        mul_le_mul_of_nonneg_left (certificate i) (mul_nonneg (pos i).le (sq_nonneg _))
      _ = _ := by ring
  have edge (i j : ι) : 2 * (A i j * (v i * x i) * (v j * x j)) ≤ c i j + c j i := by
    have h := mul_nonneg (mul_nonneg (mul_nonneg (nonneg i j) (pos i).le)
      (pos j).le) (sq_nonneg (x i - x j))
    dsimp [c]
    rw [symm j i]
    linarith
  have bound : ∑ i, ∑ j, c i j ≤ ∑ i, b i * (v i * x i)^2 := by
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

/-- Integer multipliers are sums of threshold indicators. -/
theorem layers {ι : Type} [Fintype ι] (p : ι → ℝ) (c : ι → ℕ) (N : ℕ)
    (bound : ∀ i, c i ≤ N) :
    ∑ k ∈ Finset.range N, ∑ i, (if k < c i then p i else 0) = ∑ i, (c i : ℝ) * p i := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_filter]
  have h : (Finset.range N).filter (fun k => k < c i) = Finset.range (c i) := by
    ext k
    simp only [Finset.mem_filter, Finset.mem_range]
    exact ⟨fun h => h.2, fun h => ⟨lt_of_lt_of_le h (bound i), h⟩⟩
  simp [h]

/-- The input threshold probabilities bound all outgoing thresholds.
No classical joint probability on input and output is required. -/
theorem total_bound {ι κ : Type} [Fintype ι] [Fintype κ]
    (p : ι → ℝ) (c : ι → ℕ) (q : κ → ℝ) (d : κ → ℕ) (N : ℕ)
    (hin : ∀ i, c i ≤ N) (hout : ∀ j, d j ≤ N)
    (cap : ∀ k : ℕ, (∑ j, if k < d j then q j else 0) ≤
                       ∑ i, if k < c i then p i else 0) :
    ∑ j, (d j : ℝ) * q j ≤ ∑ i, (c i : ℝ) * p i := by
  rw [← layers q d N hout, ← layers p c N hin]
  exact Finset.sum_le_sum (fun k _ => cap k)

end ReciprocalSeam.Overlap
