import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.NormalPlane

/-- R = 2Λ on the timelike tube. x is proper time in light units. -/
theorem acceleration {r v a Λ C : ℝ}
    (constraint : 2*r*a+v^2+1 = Λ*r^2)
    (first : r*(v^2+1) = Λ*r^3/3+C) :
    6*r^2*a = 2*Λ*r^3 - 3*C := by
  linear_combination 3*r*constraint - 3*first

/-- W' = w (r'' - k r) vanishes at each interior extremum of W. -/
theorem extremum {r a Λ C k : ℝ}
    (acc : 6*r^2*a = 2*Λ*r^3 - 3*C) (zero : a = k*r) :
    2*(Λ-3*k)*r^3 = 3*C := by
  rw [zero] at acc
  linear_combination -acc

theorem distinct {r s Λ C k : ℝ}
    (first : 2*(Λ-3*k)*r^3 = 3*C) (second : 2*(Λ-3*k)*s^3 = 3*C)
    (ne : r^3 ≠ s^3) : Λ = 3*k ∧ C = 0 := by
  have h : (Λ-3*k)*(r^3-s^3) = 0 := by
    linear_combination first/2 - second/2
  have hΛ := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr ne))
  rw [hΛ, sub_self, mul_zero, zero_mul] at first
  exact ⟨hΛ, by linarith⟩

assert_no_sorry acceleration
assert_no_sorry extremum
assert_no_sorry distinct
end ReciprocalSeam.NormalPlane
