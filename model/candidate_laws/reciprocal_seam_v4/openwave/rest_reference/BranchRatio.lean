import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Compare the squares of the two momentum readings after subtracting
independent rest frequencies. No choice of momentum chart is needed. -/

namespace ReciprocalSeam.BranchRatio

noncomputable section

/-- x = r y and y are the two positive energy increments.
    This is their discrepancy in squared momentum, divided by y. -/
def discrepancy (m M r y : ℝ) := (r^2 - 1) * y + 2*m*r - 2*M

theorem offsets_cancel (x y r m M : ℝ) (hx : x = r*y) :
    ((x+m)^2-m^2) - ((y+M)^2-M^2) = y * discrepancy m M r y := by
  rw [hx]
  unfold discrepancy
  ring

/-- Even a massless first branch must pay the indicated contrast.
    An independent positive rest reading increases it. -/
theorem contrast (m M r s y z : ℝ) (hm : 0 ≤ m) (hr : r ≤ s) :
    (s^2-1)*z - (r^2-1)*y ≤ discrepancy m M s z - discrepancy m M r y := by
  unfold discrepancy
  linarith [mul_nonneg hm (sub_nonneg.mpr hr)]

/-- The comparison is robust to simultaneous bounded errors in both
    squared momenta. The two settings need no shared momentum conversion
    with each other. Only the two branches within each setting do. -/
theorem two_settings (m M r s y z ε : ℝ) (hm : 0 ≤ m) (hr : r ≤ s)
    (hy : 0 < y) (hz : 0 < z)
    (first : |y * discrepancy m M r y| ≤ ε)
    (second : |z * discrepancy m M s z| ≤ ε) :
    ((s^2-1)*z - (r^2-1)*y)*y*z ≤ ε*(y+z) := by
  have bound := mul_le_mul_of_nonneg_right (contrast m M r s y z hm hr)
    (mul_pos hy hz).le
  have left := mul_le_mul_of_nonneg_right (abs_le.mp first).1 hz.le
  have right := mul_le_mul_of_nonneg_right (abs_le.mp second).2 hy.le
  linarith only [bound, left, right]

theorem no_common_square (m M r s y z : ℝ) (hm : 0 ≤ m)
    (hr : 1 < r) (hs : r ≤ s) (hy : 0 < y) (hz : y < z)
    (first : discrepancy m M r y = 0)
    (second : discrepancy m M s z = 0) : False := by
  have inc : 0 < r^2 - 1 := by nlinarith
  have next : r^2 ≤ s^2 := by nlinarith
  have lo := mul_lt_mul_of_pos_left hz inc
  have hi := mul_le_mul_of_nonneg_right next (lt_trans hy hz).le
  linarith only [lo, hi, first, second, contrast m M r s y z hm hs]

/-- At the threshold the best possible two corrected ratios coincide.
At lesser errors even the largest first ratio cannot exceed the smallest second. -/
theorem slip_barrier (x y u v e a b : ℝ)
    (limit : e * (x+y+u+v) ≤ u*y-x*v)
    (ha : a ≤ e) (hb : -e ≤ b)
    (low : 0 ≤ x+y) (high : 0 ≤ u+v) :
    (x+a)*(v-b) ≤ (u+b)*(y-a) := by
  linarith only [limit, mul_le_mul_of_nonneg_right ha high,
    mul_le_mul_of_nonneg_right hb low]

/-- On the other side a consistent assignment of squared momenta is
possible. It needs the first rest reading m to grow without bound as
the corrected ratios approach equality with a nonzero numerator. -/
theorem repair_both (m M r s y z : ℝ)
    (mass : 2*m*(r-s) = (s^2-1)*z - (r^2-1)*y)
    (second : 2*M = 2*m*r+(r^2-1)*y) :
    discrepancy m M r y = 0 ∧ discrepancy m M s z = 0 := by
  unfold discrepancy
  constructor <;> linarith only [mass, second]

assert_no_sorry slip_barrier
assert_no_sorry repair_both
assert_no_sorry offsets_cancel
assert_no_sorry contrast
assert_no_sorry two_settings
assert_no_sorry no_common_square

end
end ReciprocalSeam.BranchRatio
