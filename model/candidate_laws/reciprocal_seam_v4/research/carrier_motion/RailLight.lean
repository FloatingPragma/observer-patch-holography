import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailLight

/-- The two early paths and two late paths have the same total endpoint delays. -/
theorem offset (a d e b x y z w : ℝ)
    (ae : x+a+e ≤ 1) (db : y+d+b ≤ 1)
    (ab : 1 < z+a+b) (de : 1 < w+d+e) : x+y < z+w := by linarith

/-- The most favourable early lengths are 4u,2u and each late length
    is bounded by v. The result allows four independent route errors. -/
theorem necessary (u v eps x y z w : ℝ)
    (ae : 4*u-eps ≤ x) (db : 2*u-eps ≤ y)
    (ab : z ≤ v+eps) (de : w ≤ v+eps) (h : x+y < z+w) :
    (3*u-v)/2 < eps := by linarith

/-- The strict bound is sharp. Delays at a,e are k and at b,d are k+u/5. -/
theorem sharp (u v eps k : ℝ)
    (key : 2*k=1-(4*u-(3*u-v)/2)/5) (err : (3*u-v)/2 < eps) :
    (4*u-eps)/5+2*k < 1 ∧ (2*u-eps)/5+2*(k+u/5)<1 ∧
    1 < (v+eps)/5+2*k+u/5 := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- The distance between independently chosen positions on two segments
    is at most the greatest endpoint distance. Square form in one component. -/
theorem interpolation (a b t : ℝ) (lo : 0 ≤ t) (hi : t ≤ 1) :
    ((1-t)*a+t*b)^2 ≤ (1-t)*a^2+t*b^2 := by
  have e : (1-t)*a^2+t*b^2-((1-t)*a+t*b)^2=t*(1-t)*(a-b)^2 := by ring
  have h := mul_nonneg (mul_nonneg lo (sub_nonneg.mpr hi)) (sq_nonneg (a-b))
  linarith

assert_no_sorry offset
assert_no_sorry necessary
assert_no_sorry sharp
assert_no_sorry interpolation

end ReciprocalSeamV4.RailLight
