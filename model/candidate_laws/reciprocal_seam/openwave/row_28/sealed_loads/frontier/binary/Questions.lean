import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite averaging after conditioning each question on prior full loads.
The chain inequality and exchangeability are proved in README.md. -/
namespace ReciprocalSeam.Questions

open Finset
set_option autoImplicit false

/-- Each question appears at every rank exactly once over the cyclic orders. -/
theorem cyclic {n : ℕ} (positive : 0 < (n : ℝ))
    (cost : Fin n → Fin n → ℝ) (rank : Fin n → Equiv.Perm (Fin n))
    (bound : Fin n → ℝ) (actual : ℝ)
    (chain : ∀ j, (∑ i, cost i (rank i j)) ≤ actual)
    (single : ∀ i, bound i ≤ ∑ j, cost i j) :
    (∑ i, bound i) / n ≤ actual := by
  refine (div_le_iff₀ positive).mpr ?_
  calc
    (∑ i, bound i) ≤ ∑ i, ∑ j, cost i (rank i j) := by
      refine sum_le_sum fun i _ => ?_
      rw [Equiv.sum_comp (rank i) (cost i)]
      exact single i
    _ = ∑ j, ∑ i, cost i (rank i j) := sum_comm
    _ ≤ ∑ _j : Fin n, actual := sum_le_sum fun j _ => chain j
    _ = actual * n := by simp [mul_comm]

theorem exclusion {n k entropy capacity : ℝ} (pos : 0 < n)
    (many : 9942107695 * n ≤ 10000000000 * k)
    (answers : 41011631828/100000000000 * (k - 7/10000000000000*n)
        - n/10^40 ≤ entropy)
    (size : capacity ≤ 40774206035/100000000000*n) :
    capacity < entropy := by linarith

assert_no_sorry cyclic
assert_no_sorry exclusion
end ReciprocalSeam.Questions
