import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Appointments

/-- A uniform measurement guarantee from the first comparison.
u and v are successive squared displacements. The free rotation gives
z ≤ 2(u+v) for the first squared displacement z. -/
theorem two_waits (score : ℝ → ℝ) (z u v first second : ℝ)
    (step : z ≤ 2*(u+v))
    (zu : 0 ≤ z) (um : u ≤ 1) (vm : v ≤ 1)
    (monotone : ∀ a b : ℝ, 0 ≤ a → a ≤ b → b ≤ 1 → score a ≤ score b)
    (quarter : score z / 4 ≤ score (z/4))
    (measured : 244/100000 ≤ score z)
    (e1 : score u - 1/100000 ≤ first)
    (e2 : score v - 1/100000 ≤ second) :
    6/10000 ≤ first ∨ 6/10000 ≤ second := by
  have pos : 0 ≤ z/4 := by linarith
  by_cases h : z/4 ≤ u
  · left
    linarith only [e1, measured, quarter, monotone _ _ pos h um]
  · right
    have h' : z/4 ≤ v := by linarith
    linarith only [e2, measured, quarter, monotone _ _ pos h' vm]

assert_no_sorry two_waits
end ReciprocalSeam.OW04.Appointments
