import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! An axis projectivity fixes the two outer labels −a,d and takes
−u to 0, 0 to b and b to v. The two echo comparisons at the centre
then force a positive curvature and both horizons. -/

namespace ReciprocalSeam.Pulse
set_option autoImplicit false

/-- Multiplication by the projective matrix [[s,b],[t,1]]. -/
theorem axis {a d u b v s t : ℝ} (ha : 0 < a) (hd : 0 < d)
    (fixA : -a*s+b = -a*(1-a*t)) (fixD : d*s+b = d*(1+d*t))
    (minus : -u*s+b = 0) (plus : b*s+b=v*(1+b*t)) :
    u*(a*d+b*(d-a)) = b*a*d ∧
    v*(a*d+b^2) = 2*b*a*d+b^2*(d-a) := by
  have ad : a*d*t=b := by
    apply mul_left_cancel₀ (show a+d ≠ 0 by linarith)
    linarith [congrArg (d * ·) fixA, congrArg (a * ·) fixD]
  have s' : a*d*s = a*d+b*(d-a) := by
    linarith [congrArg (d * ·) fixA, congrArg (a * ·) ad]
  constructor
  · linarith [congrArg (u * ·) s', congrArg (a*d * ·) minus]
  · linarith [congrArg (b * ·) s', congrArg (b*v * ·) ad,
      congrArg (a*d * ·) plus]

/-- K may have either sign. Physical echo order is encoded in first and
second. Both endpoints lie in the closed static chart. -/
theorem horizon {K a d u b v : ℝ} (ha : 0 < a) (hd : 0 < d)
    (hb : 0 < b) (hv : 0 < v)
    (insideA : K*a^2 ≤ 1) (insideD : K*d^2 ≤ 1)
    (minus : u*(a*d+b*(d-a)) = b*a*d)
    (plus : v*(a*d+b^2) = 2*b*a*d+b^2*(d-a))
    (first : b ≤ u) (second : 2*b ≤ v*(1+K*b^2)) :
    0 < K ∧ a = d ∧ K*a^2 = 1 ∧ K*d^2 = 1 := by
  have hu := lt_of_lt_of_le hb first
  have hda : d ≤ a := by
    apply le_of_mul_le_mul_left _ (mul_pos hu hb)
    linarith [mul_nonneg (sub_nonneg.mpr first) (mul_pos ha hd).le]
  have kb : 1 ≤ K*a*d := by
    apply le_of_mul_le_mul_left _ (mul_pos hv (mul_pos hb hb))
    linarith [mul_le_mul_of_nonneg_left second (mul_pos ha hd).le,
      mul_nonneg (mul_pos hb hb).le (sub_nonneg.mpr hda)]
  have hk : 0 < K := by
    by_contra! h
    linarith [mul_nonpos_of_nonpos_of_nonneg h (mul_pos ha hd).le]
  have h : a = d := by
    apply le_antisymm _ hda
    apply le_of_mul_le_mul_left _ (mul_pos hk ha)
    linarith
  subst d
  exact ⟨hk, rfl, by linarith, by linarith⟩

assert_no_sorry axis
assert_no_sorry horizon
end ReciprocalSeam.Pulse
