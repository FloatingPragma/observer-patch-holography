import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Row02.Residence

variable {I : Type*} [Fintype I]

/-- Stock held from each owner's old count up to its next reading. -/
def exposure (old next stock : I → ℝ) : ℝ :=
  ∑ i, (next i - old i) * stock i

def boundary (clock stock : I → ℝ) : ℝ :=
  ∑ i, clock i * stock i

/-- A transfer at matching local counts preserves the accumulated boundary
    identity. Owners keeping their load may have any counts, including a halt. -/
theorem step (a b u v : I → ℝ) (t : ℝ)
    (same : ∀ i, v i ≠ u i → b i = t)
    (conserved : ∑ i, v i = ∑ i, u i) :
    exposure a b u = boundary b v - boundary a u := by
  have hz : ∑ i, b i * (v i - u i) = 0 := by
    calc
      _ = ∑ i, t * (v i - u i) := by
        apply Finset.sum_congr rfl
        intro i _
        by_cases h : v i = u i
        · simp [h]
        · rw [same i h]
      _ = 0 := by rw [← Finset.mul_sum, Finset.sum_sub_distrib, conserved, sub_self, mul_zero]
  unfold exposure boundary
  rw [← Finset.sum_sub_distrib, ← sub_zero (∑ i, (b i * v i - a i * u i)), ← hz,
      ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- k indexes an ordering of records, never elapsed time. For each transfer,
    only the owners whose loads change must agree on their count. -/
theorem history (clock stock : ℕ → I → ℝ) (n : ℕ)
    (matched : ∀ k < n, ∃ t, ∀ i, stock (k+1) i ≠ stock k i → clock (k+1) i = t)
    (conserved : ∀ k < n, ∑ i, stock (k+1) i = ∑ i, stock k i) :
    (∑ k ∈ Finset.range n, exposure (clock k) (clock (k+1)) (stock k)) =
    boundary (clock n) (stock n) - boundary (clock 0) (stock 0) := by
  induction n with
  | zero => simp
  | succ n ih =>
    obtain ⟨t, ht⟩ := matched n (Nat.lt_succ_self n)
    rw [Finset.sum_range_succ, ih (fun k h => matched k (Nat.lt_succ_of_lt h))
      (fun k h => conserved k (Nat.lt_succ_of_lt h)),
      step _ _ _ _ t ht (conserved n (Nat.lt_succ_self n))]
    ring

/-- Split (1,1) versus intact (2,0) on one comparison interval. -/
theorem mismatch (a h : ℝ) : (a+h) - (2*a+0*h) = h-a := by ring

end ReciprocalSeam.Row02.Residence
