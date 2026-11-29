import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Bounds used by the four-station native-loop coverage test. These concern
the declared finite clock instrument. They install no proper metric or speed
law for the material carrier. The conditional polygon comparison is made
only after positing that every calibrated station edge is a unit-speed
proper geodesic leg. -/

namespace OPH.EinsteinBranch.NativeLoopCoverage

open scoped BigOperators

/-- Censoring every failure at the deadline cannot make its mean exceed that
deadline. Thus reducing this deadline alone does not supply a proper ruler. -/
theorem censored_clock_mean_bound {n : ℕ} (probability clock : Fin n → ℝ)
    (deadline : ℝ) (hp : ∀ i, 0 ≤ probability i)
    (hnorm : ∑ i, probability i = 1)
    (hc : ∀ i, clock i ≤ deadline) :
    ∑ i, probability i * clock i ≤ deadline := by
  calc
    _ ≤ ∑ i, probability i * deadline := by
      apply Finset.sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left (hc i) (hp i)
    _ = deadline := by rw [← Finset.sum_mul, hnorm, one_mul]

/-- The existing smooth completions put each of the four calibrated edges
above 13/5. A native six-unit completion cannot be their unit-speed polygon. -/
theorem four_edge_loop_exceeds_six (first second third fourth : ℝ)
    (h₁ : 13 / 5 ≤ first) (h₂ : 13 / 5 ≤ second)
    (h₃ : 13 / 5 ≤ third) (h₄ : 13 / 5 ≤ fourth) :
    6 < first + second + third + fourth := by
  linarith

assert_no_sorry censored_clock_mean_bound
assert_no_sorry four_edge_loop_exceeds_six
#print axioms censored_clock_mean_bound
#print axioms four_edge_loop_exceeds_six

end OPH.EinsteinBranch.NativeLoopCoverage
