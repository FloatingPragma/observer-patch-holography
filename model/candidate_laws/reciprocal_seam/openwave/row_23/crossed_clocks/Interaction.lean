import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The reader checks the finite left inverse on signs and constructs
the three signed coincidences from the measured probabilities. -/
namespace ReciprocalSeam.CrossedClocks

theorem recover {n : ℕ} (A B : Fin n → Fin n → ℝ)
    (inverse : ∀ i j, ∑ r, B i r * A r j = if i = j then 1 else 0)
    (g phase : Fin n → ℝ)
    (obs : ∀ r, phase r = ∑ j, A r j * g j) (i : Fin n) :
    ∑ r, B i r * phase r = g i := by
  simp_rw [obs, Finset.mul_sum, ← mul_assoc]
  rw [Finset.sum_comm]
  simp_rw [← Finset.sum_mul, inverse]
  simp

theorem product_bound {x y z u v w : ℝ}
    (first : x^2 + y^2 + z^2 ≤ 1)
    (second : u^2 + v^2 + w^2 ≤ 1) :
    0 ≤ 1 + z*v - x*u + y*w := by
  nlinarith only [first, second, sq_nonneg (x-u), sq_nonneg (y+w), sq_nonneg (z+v)]

theorem separated {n : ℕ} (p x y z u v w : Fin n → ℝ)
    (positive : ∀ i, 0 ≤ p i)
    (first : ∀ i, x i ^ 2 + y i ^ 2 + z i ^ 2 ≤ 1)
    (second : ∀ i, u i ^ 2 + v i ^ 2 + w i ^ 2 ≤ 1) :
    0 ≤ ∑ i, p i * (1 + z i*v i - x i*u i + y i*w i) := by
  exact Finset.sum_nonneg (fun i _ =>
    mul_nonneg (positive i) (product_bound (first i) (second i)))

assert_no_sorry recover
assert_no_sorry product_bound
assert_no_sorry separated
end ReciprocalSeam.CrossedClocks
