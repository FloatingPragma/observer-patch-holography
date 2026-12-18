import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A remote occupancy comparison and a distinct fixed-volume geometry test. -/

namespace Proofs.Response

/-- The independent exchange formula at the second B contact. -/
theorem early (a b p : ℝ) :
    (1-((1-p)*a^2+p*b^2)) - (1-((1-p)*b^2+p*a^2)) =
    -(1-2*p)*(a^2-b^2) := by ring

/-- Measured contrasts of two independent mixtures. x and y are the changes in
weights assigned to positive and negative work placements, respectively. -/
theorem two_stops (d a b x y u v : ℝ) (he : u=d*(x+y)) (hl : v=a*x+b*y) :
    2*d*(a-b)*((x-y)/2) = 2*d*v - (a+b)*u := by
  rw [he, hl]
  ring

theorem late_noninjective (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a*b+b*(-a)=0 ∧ 0 < (b-(-a))/2 := by
  constructor
  · ring
  · linarith

/-- To first order let u be the relative volume change at fixed proper radius,
v the relative area change there and x the radius adjustment. -/
theorem hold_volume (u v x : ℝ) (metric : 3*v=5*u) (matched : u+3*x=0) :
    v+2*x = u := by linarith

theorem matched_errors (u v x ε δ : ℝ) (metric : |3*v-5*u| ≤ ε)
    (matched : |u+3*x| ≤ δ) : |v+2*x-u| ≤ (ε+2*δ)/3 := by
  rw [abs_le] at *
  constructor <;> linarith

assert_no_sorry early
assert_no_sorry two_stops
assert_no_sorry late_noninjective
assert_no_sorry hold_volume
assert_no_sorry matched_errors

end Proofs.Response
