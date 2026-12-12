import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.JointBirth

open Finset

/-- Finite mixtures. u and v are the two nonnegative square roots on
each product component. m is the measured correlation magnitude. -/
theorem separate {ι κ : Type} (bank : Finset ι) (lines : Finset κ)
    (u : ι → ℝ) (v : κ → ι → ℝ) (m : κ → ℝ)
    (pos : ∀ j ∈ lines, 0 ≤ m j)
    (triangle : ∀ j ∈ lines, m j ≤ ∑ i ∈ bank, u i * v j i) :
    (∑ j ∈ lines, (m j)^2) ≤
      (∑ i ∈ bank, (u i)^2) * ∑ j ∈ lines, ∑ i ∈ bank, (v j i)^2 := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun j hj => ?_
  exact (pow_le_pow_left₀ (pos j hj) (triangle j hj) 2).trans
    (Finset.sum_mul_sq_le_sq_mul_sq bank u (v j))

assert_no_sorry separate
end ReciprocalSeam.OW04.JointBirth
