import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CellClock

/-- Transmission comparison divided by the receiver's local return. -/
theorem transmit (a b u v c : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hit : c^2 = (a*u)*(b*v)) : c^2/(u*v) = a*b := by
  apply (div_eq_iff (mul_pos hu hv).ne').mpr
  rw [hit]
  ring

/-- Each of the two leading pair products shares the largest weight. -/
theorem two (a b c d : ℝ) (hd : 0 ≤ d) (hc : d ≤ c)
    (hb : c ≤ b) (ha : b ≤ a) :
    a*b ≥ a*c ∧ a*c ≥ b*c ∧ b*c ≥ c*d := by
  have h : 0 ≤ c := hd.trans hc
  exact ⟨mul_le_mul_of_nonneg_left hb (h.trans (hb.trans ha)),
    mul_le_mul_of_nonneg_right ha h,
    by rw [mul_comm c d]; exact mul_le_mul_of_nonneg_right (hc.trans hb) h⟩

theorem weights (a b c : ℝ) (hb : b ≠ 0) (hc : c ≠ 0) :
    (a*c)/(b*c)=a/b := by field_simp

/-- One compressed shift comparison, clearing the unknown response. -/
theorem shift (x y z u v : ℝ) (hx : x ≠ 0) (h : y*x=z*x) :
    (y*u-v)-(z*u-v)=0 := by
  have h1 : y=z := mul_right_cancel₀ hx h
  rw [h1, sub_self]

/-- A change of local origin cancels in the difference. -/
theorem elapsed (t a b r : ℝ) :
    (t+b*r)-(t+a*r)=(b-a)*r := by ring

theorem velocity (d h t : ℝ) : (d/h)/t=d/(h*t) := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

assert_no_sorry transmit
assert_no_sorry two
assert_no_sorry weights
assert_no_sorry shift
assert_no_sorry elapsed
assert_no_sorry velocity

end ReciprocalSeamV4.CellClock
