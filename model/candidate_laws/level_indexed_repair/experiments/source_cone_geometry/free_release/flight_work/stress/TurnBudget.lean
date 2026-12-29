import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.FlightTurnBudget

/-- One coordinate of a closed flight. An offset common to every segment's
momentum cancels from its virial. Apply to each surveyed spatial coordinate. -/
theorem common_offset {n : ℕ} (dx p : Fin n → ℝ) (b : ℝ)
    (closed : ∑ i, dx i = 0) :
    (∑ i, dx i * (p i + b)) = ∑ i, dx i * p i := by
  simp_rw [mul_add]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, closed, zero_mul, add_zero]

/-- Three separately registered tips. Each projection is in that tip's own
outward direction. `lower` may include the aperture factor. The total
includes momentum passed on to the supports as well as endpoint recoil. -/
theorem registered_tips (incoming outgoing recoil support : Fin 3 → ℝ)
    (lower : ℝ) (enters : ∀ i, lower ≤ incoming i)
    (leaves : ∀ i, outgoing i ≤ -lower)
    (balance : ∀ i, recoil i + support i = incoming i - outgoing i) :
    6 * lower ≤ ∑ i, (recoil i + support i) := by
  have pair (i : Fin 3) : 2 * lower ≤ recoil i + support i := by
    rw [balance i]
    linarith [enters i, leaves i]
  rw [Fin.sum_univ_three]
  linarith [pair 0, pair 1, pair 2]

assert_no_sorry common_offset
assert_no_sorry registered_tips

end OPH.FlightTurnBudget
