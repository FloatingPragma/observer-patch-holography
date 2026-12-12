import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The one-edge contribution to the balance and the compact line bound.
The experiment checks incidence, areas, projections and pulses separately. -/
namespace ReciprocalSeam.OW04.LocalCurrent

theorem edge (a b y z : ℝ) (h : b - a = (y - z)/3) :
    (b^2 - a^2)/2 - y * (a+b)/3 = -(a+b)*(y+z)/6 := by
  have t := congrArg (fun w : ℝ => w * (a+b)) h
  dsimp at t
  linarith

theorem face (s A B t : ℝ) (ha : 0 < A) (h : t^2 ≤ 6*A*s) :
    s/3 ≤ s/2 + A*B*(B - t/(3*A)) := by
  have h' : 0 < 3*A := by linarith
  have eq : 3*A * (t/(3*A)) = t := by
    exact mul_div_cancel₀ _ (ne_of_gt h')
  apply le_of_mul_le_mul_left _ (show 0 < 36*A by linarith)
  have el := congrArg (fun w : ℝ => 12*A*B*w) eq
  dsimp at el
  linarith [sq_nonneg (6*A*B-t)]

noncomputable def invariant (x y : ℝ) : ℝ := x^2 + 7*y^2 - 7*x*y/3

theorem rotate (x y : ℝ) :
    invariant (x + 7*(y - x/3)/3) (y - x/3) = invariant x y := by
  unfold invariant
  ring

theorem bound (x y : ℝ) (h : invariant x y = 1) :
    (1-x)^2 ≤ (2115/1000 : ℝ)^2 := by
  unfold invariant at h
  have b : 29*x^2 ≤ 36 := by linarith [sq_nonneg (6*y-x)]
  have lo : -(1115/1000 : ℝ) ≤ x := by linarith [sq_nonneg (x + 1115/1000)]
  linarith

assert_no_sorry edge
assert_no_sorry face
assert_no_sorry rotate
assert_no_sorry bound
end ReciprocalSeam.OW04.LocalCurrent
