import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/- Scalar transfer of the checked gap differences to the variational
   comparison. The kinetic equivalence and matching are checked separately. -/
namespace ReciprocalSeam.Circuit

open Finset

/-- The means are numbers of empty seats in corresponding gaps. The common
    kinetic contribution cancels on the trial transported from P to N. -/
theorem compareTrial {n : ℕ} (delta mean : Fin n → ℝ)
    (nonneg : ∀ i, 0 ≤ delta i) (gaps : ∀ i, 0 ≤ mean i)
    (p trial nmin : ℝ) (lower : nmin ≤ trial)
    (matchCost : 108 * (p - trial) = ∑ i, delta i * (1 + mean i)) :
    (∑ i, delta i) ≤ 108 * (p - nmin) := by
  have h : (∑ i, delta i) ≤ ∑ i, delta i * (1 + mean i) := by
    apply sum_le_sum
    intro i _
    nlinarith [mul_nonneg (nonneg i) (gaps i)]
  linarith

/-- Each index is one unit of squared source weight. Both arrays have
    already been put in matching order by the verified bijection. -/
theorem weighted (p n d : Fin 162 → ℝ)
    (total : (∑ i, d i) = 162 * 22)
    (diff : ∀ i, d i ≤ 108 * (p i - n i)) :
    22 / 108 ≤ ((∑ i, p i) - ∑ i, n i) / 162 := by
  have h : (∑ i, d i) ≤ ∑ i, 108 * (p i - n i) := by
    exact sum_le_sum fun i _ => diff i
  rw [← mul_sum, sum_sub_distrib] at h
  linarith

end ReciprocalSeam.Circuit
