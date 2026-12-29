import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Components are energy and directed momentum times c, in one laboratory.
Beam is the incoming E - c p_parallel, and support is the net supplied
component. The target, accepted radiation and unobserved outgoing products
are counted separately. -/
namespace OPH.BackwardBudget

theorem residual_nonnegative {energy longitudinal : ℝ}
    (causal : longitudinal ≤ energy) : 0 ≤ energy - longitudinal := sub_nonneg.mpr causal

/-- A forward null contribution costs zero in the minus component. -/
theorem forward_null (energy : ℝ) : energy - energy = 0 := sub_self energy

/-- Null radiation with p_parallel c / E at most cmax contributes
at least (1 - cmax) times its measured energy. Add the bounds for all rays. -/
theorem radiation_lower {energy cosine cmax : ℝ} (positive : 0 ≤ energy)
    (angle : cosine ≤ cmax) :
    (1 - cmax) * energy ≤ energy - cosine * energy := by
  nlinarith [mul_nonneg (sub_nonneg.mpr angle) positive]

/-- A detector may collect any finite set of rays in the same cone. -/
theorem finite_cone {α : Type*} (rays : Finset α) (energy cosine : α → ℝ)
    (cmax : ℝ) (positive : ∀ i ∈ rays, 0 ≤ energy i)
    (angle : ∀ i ∈ rays, cosine i ≤ cmax) :
    (1 - cmax) * (∑ i ∈ rays, energy i) ≤
      ∑ i ∈ rays, (energy i - cosine i * energy i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => radiation_lower (positive i hi) (angle i hi)

/-- The initial target and externally provided inputs bound the accepted
radiation with no assumptions about the masses of unobserved final products. -/
theorem cone_bound {target targetMax beam support budget accepted energy k residual : ℝ}
    (targetLimit : target ≤ targetMax) (inputLimit : beam + support ≤ budget)
    (cone : k * energy ≤ accepted) (causalRest : 0 ≤ residual)
    (balance : target + beam + support = accepted + residual) (hk : 0 < k) :
    energy ≤ (targetMax + budget) / k := by
  apply (le_div_iff₀ hk).mpr
  nlinarith

theorem backward_at_rest {mass beam support accepted energy residual : ℝ}
    (input : beam + support ≤ 0) (backward : 2 * energy = accepted)
    (causalRest : 0 ≤ residual) (balance : mass + beam + support = accepted + residual) :
    2 * energy ≤ mass := by linarith

theorem finite_resolution_test {energy : ℝ} (lower : 258 ≤ energy) :
    (199 / 100 : ℝ) * energy > 511 + 2 := by linarith

end OPH.BackwardBudget
