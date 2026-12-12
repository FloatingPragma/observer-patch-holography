import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A rigid impulse on a positive relativistic branch has convex energy
even if the incident momentum was unresolved. Put any fixed transverse
part in r. The variables p and d include the common velocity conversion. -/

namespace ReciprocalSeam.Impulse

theorem convex (r p d a b c : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (left : a^2 = r^2 + (p-d)^2)
    (mid : b^2 = r^2 + p^2)
    (right : c^2 = r^2 + (p+d)^2) : 2*b ≤ a+c := by
  have h : (a*c)^2 - (b^2-d^2)^2 = 4*(r*d)^2 := by
    rw [mul_pow, left, right, mid]
    ring
  have ac : b^2-d^2 ≤ a*c := by
    by_contra! bad
    have aux := mul_pos (sub_pos.mpr bad)
      (add_pos_of_pos_of_nonneg (lt_of_le_of_lt (mul_nonneg ha hc) bad)
        (mul_nonneg ha hc))
    nlinarith [sq_nonneg (r*d)]
  by_contra! bad
  have aux := mul_pos (sub_pos.mpr bad)
    (add_pos_of_pos_of_nonneg (lt_of_le_of_lt (add_nonneg ha hc) bad)
      (add_nonneg ha hc))
  nlinarith

theorem packet {ι : Type*} (s : Finset ι) (w a b c : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, 2*b i ≤ a i + c i) :
    0 ≤ ∑ i ∈ s, w i * (a i + c i - 2*b i) :=
  Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sub_nonneg.mpr (h i hi)))

/-- Any constant offset and any positive calibration preserve the sign. -/
theorem anchored (a b c offset scale : ℝ) (hs : 0 < scale) (hf : a+c < 2*b) :
    scale*(a+offset) + scale*(c+offset) < 2*(scale*(b+offset)) := by
  nlinarith [mul_pos hs (sub_pos.mpr hf)]

end ReciprocalSeam.Impulse
