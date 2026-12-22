import Mathlib

namespace OPH.MamenasVisser.PhaseTransport

/-- Product-qubit correlation vectors in the unit ball cannot cross the
    Bell-fidelity ceiling. The second vector includes the Y sign reversal. -/
theorem product_record_ceiling {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (x y : E) (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) :
    (1 + inner ℝ x y) / 4 ≤ (1/2:ℝ) := by
  have hcs := real_inner_le_norm x y
  have hp : ‖x‖ * ‖y‖ ≤ 1 := calc
    ‖x‖ * ‖y‖ ≤ 1 * 1 := mul_le_mul hx hy (norm_nonneg y) (by norm_num)
    _ = 1 := by ring
  linarith

/-- The product ceiling passes to every finite convex record mixture. -/
theorem separable_record_ceiling {ι : Type*} [Fintype ι]
    (weights fidelity : ι → ℝ) (positive : ∀ i, 0 ≤ weights i)
    (normalized : ∑ i, weights i = 1) (bound : ∀ i, fidelity i ≤ (1/2:ℝ)) :
    ∑ i, weights i * fidelity i ≤ (1/2:ℝ) := by
  calc
    ∑ i, weights i * fidelity i ≤ ∑ i, weights i * (1/2:ℝ) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (bound i) (positive i)
    _ = (∑ i, weights i) * (1/2:ℝ) := (Finset.sum_mul _ _ _).symm
    _ = (1/2:ℝ) := by rw [normalized,one_mul]

/-- The observed native channel's three exact correlations cross that ceiling. -/
theorem native_Bell_witness :
    (1+(1/2:ℝ)-(-1/2)+(1/2))/4 = (5/8:ℝ) ∧ (1/2:ℝ) < 5/8 := by norm_num

end OPH.MamenasVisser.PhaseTransport
