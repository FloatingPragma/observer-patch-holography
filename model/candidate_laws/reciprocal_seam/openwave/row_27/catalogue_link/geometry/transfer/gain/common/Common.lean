import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.HeldLaunch
set_option autoImplicit false

/-- Compare two charge histories on two backgrounds. In each interval the
    backgrounds differ by the same gradient. The two histories may vary
    arbitrarily with the interval. -/
theorem residence {T I J : Type*} [Fintype T] [Fintype I] [Fintype J]
    (D : I → J → ℝ) (p : I → ℝ) (g : J → ℝ)
    (E F : T → J → ℝ) (q : T → I → ℝ) (γ : ℝ)
    (gradient : ∀ j, g j = ∑ i, D i j * p i)
    (charge : ∀ t i, q t i = ∑ j, D i j * (E t j - F t j)) :
    (∑ t, ∑ j, -γ * (((E t j + g j)^2 - (F t j + g j)^2) -
                         ((E t j)^2 - (F t j)^2))) =
    -2*γ * ∑ t, ∑ i, p i * q t i := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro t _
  simp_rw [charge, Finset.mul_sum]
  rw [Finset.sum_comm (s := (Finset.univ : Finset I))]
  apply Finset.sum_congr rfl
  intro j _
  rw [show -γ * (((E t j + g j)^2 - (F t j + g j)^2) -
    ((E t j)^2 - (F t j)^2)) = (-2*γ*(E t j - F t j))*g j by ring]
  rw [gradient, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intros
  ring

/-- Every interval coefficient on the two alternatives can be reversed.
    A full swap between intervals balances the exposure. -/
theorem echo (γ u v b : ℝ) :
    (-γ*((u+b)^2-(v+b)^2)+γ*(u^2-v^2)) +
    (-γ*((v+b)^2-(u+b)^2)+γ*(v^2-u^2)) = 0 := by ring

theorem planted :
    (81:ℝ)/(2*1024*972) = 1/24576 ∧
    (441:ℝ)/(2*1024*972) = 49/221184 := by norm_num

assert_no_sorry residence
assert_no_sorry echo
assert_no_sorry planted
end ReciprocalSeam.HeldLaunch
