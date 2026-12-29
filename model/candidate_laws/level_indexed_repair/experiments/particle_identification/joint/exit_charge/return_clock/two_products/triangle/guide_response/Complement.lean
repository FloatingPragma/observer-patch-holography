import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith

namespace OPH.ComplementaryRecoil

variable {E : Type*} [SeminormedAddCommGroup E]

/-- Differences of any (possibly nonlinear) calibration of two job menus
cancel when the two measured menus exchange roles. -/
theorem reverseMenus {M : Type*} (cal : M → E) (a b : M) :
    (cal b - cal a) + (cal a - cal b) = 0 := by abel

/-- p and k are the total product momenta in a pair and a complementary
single experiment, expressed in the same frame after a rest preparation.
i and j are the net external transfer after other guide effects are allowed
for. x and y are the two actual parent momentum changes. -/
theorem complementaryBound {p k i j x y : E} {budget mismatch : ℝ}
    (pair : p + x = i) (single : k + y = j)
    (outside : ‖i + j‖ ≤ budget) (parent : ‖x + y‖ ≤ mismatch) :
    ‖k‖ - budget - mismatch ≤ ‖p‖ := by
  have h : p + k = (i + j) - (x + y) := by
    rw [← pair, ← single]
    abel
  have sub : ‖p + k‖ ≤ ‖i + j‖ + ‖x + y‖ := by
    rw [h]
    exact norm_sub_le _ _
  have eqn : k = (p + k) - p := by abel
  have tri : ‖k‖ ≤ ‖p + k‖ + ‖p‖ := by
    calc
      ‖k‖ = ‖(p + k) - p‖ := congrArg norm eqn
      _ ≤ _ := norm_sub_le _ _
  linarith

/-- With one common unmeasured total C across the three menus, closing one
pair predicts the other pair's full vector from two single experiments. -/
theorem transferClosure {pa pb ka kb common : E}
    (first : pa + ka = common) (second : pb + kb = common) (closed : pa = 0) :
    pb = ka - kb := by
  apply eq_sub_iff_add_eq.mpr
  simpa [← first, closed] using second

end OPH.ComplementaryRecoil
