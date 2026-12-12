import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.TwoFronts

/-- Output at the first endpoint, in load units. -/
def out (x y : ℕ) : ℕ := if (x = 2 ∧ y = 0) ∨ (y = 2 ∧ x = 0) then 1 else x

theorem conserved (x y : ℕ) : out x y + out y x = x + y := by
  unfold out
  split_ifs <;> omega

theorem monotone (x y u v : ℕ) (hu : u ≤ 2) (hv : v ≤ 2) (a : x ≤ u) (b : y ≤ v) :
    out x y ≤ out u v := by
  unfold out
  split_ifs <;> omega

/-- A double gap at an endpoint cannot be re-created by a comparison. -/
theorem noReunion (x y u v : ℕ) (hu : u ≤ 2) (a : u ≤ x + 1) :
    out u v ≤ out x y + 1 := by
  unfold out
  split_ifs <;> omega

theorem fork (x : ℕ) (h : x = 0 ∨ x = 2) :
    out 2 x = out 0 x + 1 ∧ out x 2 = out x 0 + 1 := by
  rcases h with rfl | rfl <;> decide

theorem step (x y : ℕ) (hx : x + 1 ≤ 2) (hy : y ≤ 2)
    (move : out y (x+1) ≠ out y x) :
    (y = 0 ∨ y = 2) ∧ out (x+1) y = 1 ∧ out x y = 1 ∧
    out y (x+1) = out y x + 1 := by
  have h : x = 0 ∨ x = 1 := by omega
  have k : y = 0 ∨ y = 1 ∨ y = 2 := by omega
  rcases h with rfl | rfl <;> rcases k with rfl | rfl | rfl <;> revert move <;> decide

/-- d records weight drops along the path. Four times the variance
in charge units is the sum of the squared drops. -/
theorem resistance {n : ℕ} (d : Fin n → ℝ) (h : ∑ j, d j = 1) :
    (n : ℝ)^2 * (∑ j, d j ^ 2) - n =
    ∑ j, ((n : ℝ) * d j - 1)^2 := by
  have eq : ∀ j, ((n : ℝ) * d j - 1)^2 =
      (n : ℝ)^2 * d j^2 - 2 * (n : ℝ) * d j + 1 := by intro j; ring
  simp_rw [eq]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, h]
  simp
  ring

assert_no_sorry conserved
assert_no_sorry monotone
assert_no_sorry noReunion
assert_no_sorry fork
assert_no_sorry step
assert_no_sorry resistance

end ReciprocalSeam.TwoFronts
