import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

open scoped BigOperators

namespace OPH.RadialCoherence

/-- The signed sum saturates the common-amplitude bound only when its pairwise
differences carry no power. This identity is pointwise, before taking means. -/
theorem pair_loss {ι : Type*} [Fintype ι] (x : ι → ℝ) :
    (∑ i, ∑ j, (x i - x j)^2) =
      2 * (Fintype.card ι : ℝ) * (∑ i, (x i)^2) - 2 * (∑ i, x i)^2 := by
  have row (i : ι) : (∑ j, (x i - x j)^2) =
      (Fintype.card ι : ℝ) * x i ^ 2 - 2 * x i * (∑ j, x j) + ∑ j, x j ^ 2 := by
    simp_rw [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    simp
  simp_rw [row, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    ← Finset.sum_mul]
  simp
  simp only [← Finset.mul_sum]
  ring

/-- Two equally noisy cut readings with zero residual must attain the two-cut
variance lower bound in the difference and upper bound in the sum. -/
theorem two_cut_discriminator {v cov sumVar diffVar : ℝ}
    (sum_rule : sumVar = 2*v + 2*cov) (difference_rule : diffVar = 2*v - 2*cov) :
    sumVar + diffVar = 4*v ∧ (sumVar = 4*v ↔ diffVar = 0) ∧
      (sumVar = 0 ↔ cov = -v) := by
  refine ⟨by linarith, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> intro h <;> linarith

end OPH.RadialCoherence
