import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra used after the instrument, interpolation and metric hypotheses.
The archive observations and the geometric identities are separate checks. -/

namespace Spindle.Optical

/-- The two blocks of a central perturbation contribute to one force. -/
theorem response (a b : ℝ) :
    (2*(a/3)-3*(-b/2))/5 = (2*(a/3)+3*(b/2))/5 := by ring

/-- A restored common intercept cancels from the two angular responses. -/
theorem slope (x y c d : ℝ) (hne : y ≠ x) :
    ((d+y*c)-(d+x*c))/(y-x) = c := by
  apply (div_eq_iff (sub_ne_zero.mpr hne)).mpr
  ring

/-- A concave radial distance cannot fall and then rise between null cuts. -/
theorem ordered (a b c t : ℝ) (hl : b < a) (hr : b < c)
    (ht : 0 ≤ t) (hu : t ≤ 1)
    (h : t*a + (1-t)*c ≤ b) : False := by
  have h₁ := mul_nonneg ht (sub_nonneg.mpr (le_of_lt hl))
  have h₂ := mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr (le_of_lt hr))
  rcases lt_or_eq_of_le ht with hp|hp
  · nlinarith [mul_pos hp (sub_pos.mpr hl)]
  · rw [← hp] at h
    linarith

/-- The concave response profile stays away from zero for u>0. -/
theorem regular (u s t A B m : ℝ) (hs : s ≤ u) (ht : t ≤ u)
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hm : A+B ≤ 1-m) (hu : 0 ≤ u) :
    m*u ≤ u-A*s-B*t := by
  nlinarith [mul_le_mul_of_nonneg_left hs ha, mul_le_mul_of_nonneg_left ht hb,
    mul_le_mul_of_nonneg_right hm hu]

/-- Lower bound for a second derivative along either radial ray.
Here d bounds p'/p from below and e bounds p''/p' from below.
The other two terms bound the adverse time derivatives. -/
theorem radial (p v a b w d e y z : ℝ) (hp : 0 ≤ p)
    (hv : d*p ≤ v) (ha : e*v ≤ a)
    (hb : 0 ≤ b) (hs : 0 ≤ b*e-y) (hc : z ≤ d*(b*e-y))
    (bound : b*a-y*v-z*p ≤ w) : 0 ≤ w := by
  nlinarith [mul_le_mul_of_nonneg_left ha hb,
    mul_le_mul_of_nonneg_left hv hs, mul_le_mul_of_nonneg_right hc hp]

/-- After integration a slower profile controls the sign even if the
faster profile has the opposite change on every direction. -/
theorem trend (x y lo hi : ℝ) (h : lo ≤ x) (k : |y| ≤ hi)
    (gap : hi < lo) : 0 < x + y ∧ -x + y < 0 := by
  obtain ⟨l, r⟩ := abs_le.mp k
  constructor <;> linarith

assert_no_sorry response
assert_no_sorry slope
assert_no_sorry ordered
assert_no_sorry regular
assert_no_sorry radial
assert_no_sorry trend
#print axioms response
#print axioms slope
#print axioms ordered
#print axioms regular
#print axioms radial
#print axioms trend
end Spindle.Optical
