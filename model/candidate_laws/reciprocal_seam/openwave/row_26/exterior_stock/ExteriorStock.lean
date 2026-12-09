import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.ReciprocalSeam.ExteriorStock

/-- Electric energy change when a colour stock at 249 crosses to the vacancy at 254. -/
noncomputable def bias (f : ℝ) : ℝ := ((f - 1)^2 - f^2) / 18

/-- The two oriented launches occupy opposite ends of the same dressed sector. -/
theorem reversed_bias (f : ℝ) :
    (((f - 1) + 1)^2 - (f - 1)^2) / 18 = -bias f := by
  unfold bias
  ring

/-- Eliminate the locally measured neutral reference from the fourth-order
    Taylor coefficients of the charged and neutral exchange probabilities. -/
theorem reference_coefficient (d : ℝ) :
    -(1 + d^2) / 48 - (-(1 : ℝ) / 48) = (-d^2 / 3) * (1 / 4)^2 := by
  ring

/-- Native second-moment transfer at the third face advance, with the same
    signed preparation weights in the flux, energy, and crossing comparisons. -/
theorem source_to_exterior {n : ℕ} (weights flux : Fin n → ℝ) (energy : ℝ)
    (mass_eq : ∑ i, weights i = 0)
    (mean_eq : ∑ i, weights i * flux i = 0)
    (second : ∑ i, weights i * (flux i)^2 = 7/59049 * energy) :
    ∑ i, weights i * (-(bias (flux i))^2 / 3) = -(7/14348907) * energy := by
  calc
    _ = ∑ i, ((-(1:ℝ)/243) * (weights i * (flux i)^2)
             + (1/243) * (weights i * flux i) + (-1/972) * weights i) := by
      apply Finset.sum_congr rfl
      intro i _
      unfold bias
      ring
    _ = _ := by
      simp only [Finset.sum_add_distrib, ← Finset.mul_sum, mass_eq, mean_eq, second]
      ring

end OPH.ReciprocalSeam.ExteriorStock
