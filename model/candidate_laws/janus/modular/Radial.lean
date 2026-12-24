import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Two independent returns and a necessary radial comparison

Here h is the entropy per oblique comparison. The radial test takes as
input the independently surveyed squared distances of two locations.
-/

namespace Janus.Regional

/-- Each return measures the probability change for its own axis. The
mixed survey has two turns. The angular multiplicity has slope L per
change in the number of oblique turns, with L depending on the menu. -/
theorem two_returns (h L m n p q : ℝ)
    (left : 5*m = 2*p) (right : 5*n = 2*q) :
    h*(p+q) = (5/2)*h*(m+n) ∧
    (h-L)*(p+q) = (5/2)*(h-L)*(m+n) ∧
    L*(p+q) = (5/2)*L*(m+n) := by
  have total : p+q = 5/2*(m+n) := by linarith
  rw [total]
  exact ⟨by ring, by ring, by ring⟩

/-- For one positive amount moved toward the centre, radius times its
flat-diamond response cannot fall. u and v are the squared distances
after and before the move. x and y are the two squared survey radii. -/
theorem inward (u v x y m : ℝ) (order : u ≤ v) (nested : x ≤ y)
    (positive : 0 ≤ m) :
    m*(max 0 (x-u) - max 0 (x-v)) ≤ m*(max 0 (y-u) - max 0 (y-v)) := by
  apply mul_le_mul_of_nonneg_left _ positive
  rcases le_total x u with a | a
  · rw [max_eq_left (sub_nonpos.mpr a), max_eq_left (sub_nonpos.mpr (le_trans a order))]
    have h : max 0 (y-v) ≤ max 0 (y-u) := max_le_max le_rfl (by linarith)
    linarith
  · rw [max_eq_right (sub_nonneg.mpr a), max_eq_right (sub_nonneg.mpr (le_trans a nested))]
    have h : max 0 (y-v) ≤ y-x+max 0 (x-v) := by
      apply max_le
      · linarith [le_max_left (0:ℝ) (x-v)]
      · linarith [le_max_right (0:ℝ) (x-v)]
    linarith

/-- If the inner response is s and the outer response vanishes, the
common error on a doubled radius is at least s/3. -/
theorem inward_error (s small large err : ℝ) (consistent : small ≤ 2*large)
    (inner : |s-small| ≤ err) (outer : |large| ≤ err) : s/3 ≤ err := by
  linarith only [(abs_le.mp inner).2, (abs_le.mp outer).2, consistent]

#print axioms two_returns
#print axioms inward
#print axioms inward_error

end Janus.Regional
