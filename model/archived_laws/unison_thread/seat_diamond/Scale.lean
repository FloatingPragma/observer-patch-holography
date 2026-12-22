import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
General radius ratio L for the flat ball comparison of Radii.lean.
Keep the same centre, frame, distances, variation and calibration.
Orient the common single-sign profile positively. All sites summed
below belong to the smaller ball. New outer contributions must have
the same sign. A ratio of record durations does not establish L.

Use bits per unit f. The inner entropy derivative is −1 for the
six-word baseline and the outer derivative is −s. Keep s signed if
the measured derivative reverses. Errors are absolute slope errors.
-/

namespace Thread.Scale
noncomputable section

def W (R r : ℝ) := (R^2 - r^2) / (2*R)

theorem difference (R r L : ℝ) (hR : 0 < R) (hL : 1 < L) :
    W (L*R) r - L * W R r = (L^2-1)*r^2 / (2*L*R) := by
  have hp : 0 < L := by linarith
  unfold W
  field_simp
  ring

theorem grows (R r L : ℝ) (hR : 0 < R) (hL : 1 < L) :
    L * W R r ≤ W (L*R) r := by
  apply sub_nonneg.mp
  rw [difference R r L hR hL]
  have hp : 0 < L := by linarith
  have hsq : 0 ≤ L^2 - 1 := by nlinarith
  exact div_nonneg (mul_nonneg hsq (sq_nonneg r))
    (mul_pos (mul_pos (by norm_num) hp) hR).le

variable {I : Type*} [Fintype I]

def response (weight radius : I → ℝ) (R : ℝ) :=
  ∑ i, weight i * W R (radius i)

theorem summed (weight radius : I → ℝ) (R L extra : ℝ)
    (hw : ∀ i, 0 ≤ weight i) (hR : 0 < R) (hL : 1 < L) (he : 0 ≤ extra) :
    L * response weight radius R ≤ response weight radius (L*R) + extra := by
  apply le_trans _ (le_add_of_nonneg_right he)
  unfold response
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (grows R _ L hR hL) (hw i)

theorem budget (L s e₁ e₂ ε₁ ε₂ : ℝ) (hL : 1 < L) (scale : L * e₁ ≤ e₂)
    (inner : |e₁ - 1| ≤ ε₁) (outer : |e₂ - s| ≤ ε₂) :
    L - s ≤ L * ε₁ + ε₂ := by
  have hp : 0 ≤ L := by linarith
  linarith [mul_le_mul_of_nonneg_left (abs_le.mp inner).1 hp, (abs_le.mp outer).2]

theorem upper (L s e₁ e₂ ε₁ ε₂ : ℝ) (hL : 1 < L) (scale : L * e₁ ≤ e₂)
    (inner : |e₁ - 1| ≤ ε₁) (outer : |e₂ - s| ≤ ε₂) (resolved : ε₁ < 1) :
    L ≤ (s + ε₂) / (1 - ε₁) := by
  apply (le_div_iff₀ (sub_pos.mpr resolved)).mpr
  linarith [budget L s e₁ e₂ ε₁ ε₂ hL scale inner outer]

assert_no_sorry difference
assert_no_sorry grows
assert_no_sorry summed
assert_no_sorry budget
assert_no_sorry upper

end
end Thread.Scale
