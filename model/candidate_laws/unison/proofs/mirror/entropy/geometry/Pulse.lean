import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Two pulse gains, an unknown common volume and a separate contaminating response. -/
namespace Proofs.Pulse

/-- A nonzero change invisible to two scalar rows forces their determinant to vanish. -/
theorem two_rows (a b c d x y : ℝ) (nonzero : x ≠ 0 ∨ y ≠ 0)
    (left : a*x + b*y = 0) (right : c*x + d*y = 0) : a*d-b*c=0 := by
  rcases nonzero with hx | hy
  · apply (mul_eq_zero.mp (show (a*d-b*c)*x=0 by
      linear_combination d*left-b*right)).resolve_right hx
  · apply (mul_eq_zero.mp (show (a*d-b*c)*y=0 by
      linear_combination a*right-c*left)).resolve_right hy

/-- At least one unit of freedom survives one unknown volume restriction
on a two-dimensional zero-entropy plane. -/
theorem common_volume (p q : ℝ) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧ p*x+q*y=0 := by
  by_cases hp : p = 0
  · exact ⟨1,0,Or.inl one_ne_zero,by simp [hp]⟩
  exact ⟨-q,p,Or.inr hp,by ring⟩

/-- If the contaminating output u is H * w in the measured angular pair,
there is just one scalar correction v * w to the normalized determinant. -/
theorem corrected_det (a b c d p q x y : ℝ) :
    (a-(a*x+b*y)*p)*(d-(c*x+d*y)*q)-(b-(a*x+b*y)*q)*(c-(c*x+d*y)*p)
    =(a*d-b*c)*(1-(p*x+q*y)) := by ring

assert_no_sorry two_rows
assert_no_sorry common_volume
assert_no_sorry corrected_det

end Proofs.Pulse
