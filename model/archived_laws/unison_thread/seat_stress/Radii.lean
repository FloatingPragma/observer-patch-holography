import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Test the flat ball first law (spacetime paper, lem:modular-first-law)
at radii R and 2R. Fix the centre, frame, source variation and units.
Orient a single-sign profile so its weights are nonnegative, including
the common calibration and volume elements. Each old site in the
inner ball keeps its radius and weight. Additional outer contributions
must have the same sign.

The six-word entropy has slope −log 2 at equal-input fraction 1/2.
Reusing its magnitude unchanged at both radii is the hypothesis
under test. Nothing here determines the entropy of a larger register.
-/

namespace Thread.Radii
noncomputable section

def W (R r : ℝ) := (R^2 - r^2) / (2*R)

theorem difference (R r : ℝ) (hR : 0 < R) :
    W (2*R) r - 2 * W R r = 3*r^2 / (4*R) := by
  unfold W
  field_simp
  ring

theorem grows (R r : ℝ) (hR : 0 < R) : 2 * W R r ≤ W (2*R) r := by
  apply sub_nonneg.mp
  rw [difference R r hR]
  exact div_nonneg (mul_nonneg (by norm_num) (sq_nonneg r))
    (mul_pos (by norm_num) hR).le

variable {I : Type*} [Fintype I]

def response (weight radius : I → ℝ) (R : ℝ) :=
  ∑ i, weight i * W R (radius i)

theorem summed (weight radius : I → ℝ) (R : ℝ)
    (hw : ∀ i, 0 ≤ weight i) (hR : 0 < R) :
    2 * response weight radius R ≤ response weight radius (2*R) := by
  unfold response
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (grows R _ hR) (hw i)

theorem budget (s e₁ e₂ ε₁ ε₂ : ℝ) (scale : 2 * e₁ ≤ e₂)
    (inner : |e₁ - s| ≤ ε₁) (outer : |e₂ - s| ≤ ε₂) :
    s ≤ 2 * ε₁ + ε₂ := by
  linarith [(abs_le.mp inner).1, (abs_le.mp outer).2]

theorem errorFloor (s e₁ e₂ : ℝ) (scale : 2 * e₁ ≤ e₂) :
    s / 3 ≤ max |e₁ - s| |e₂ - s| := by
  have h := budget s e₁ e₂ _ _ scale (le_max_left _ |e₂ - s|) (le_max_right |e₁ - s| _)
  linarith

theorem sixWords (weight radius : I → ℝ) (R extra : ℝ)
    (hw : ∀ i, 0 ≤ weight i) (hR : 0 < R) (hExtra : 0 ≤ extra) :
    Real.log 2 / 3 ≤ max |response weight radius R - Real.log 2|
      |response weight radius (2*R) + extra - Real.log 2| := by
  exact errorFloor _ _ _ ((summed weight radius R hw hR).trans (le_add_of_nonneg_right hExtra))

assert_no_sorry difference
assert_no_sorry grows
assert_no_sorry summed
assert_no_sorry budget
assert_no_sorry errorFloor
assert_no_sorry sixWords

end
end Thread.Radii
