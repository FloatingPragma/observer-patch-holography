import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Directional power slopes. The optical reduction and the rational
    matrix signs are checked separately on the five-port construction. -/
namespace OPH.ReciprocalSeam.Optical

def slope (p h a b r s : ℝ) : ℝ :=
  2 * (p * (a + 16*b) - h * (a + 16*b + a*r + 16*b*s))

theorem first_direction (p h b r s : ℝ) :
    slope p h (-16*b) b r s = 32 * b * (r-s) * h := by
  unfold slope
  ring

theorem late (p h b r s : ℝ) (hh : 0 < h) (hb : 0 < b) (hrs : s < r) :
    0 < slope p h (-16*b) b r s := by
  rw [first_direction]
  exact mul_pos (mul_pos (mul_pos (by norm_num) hb) (sub_pos.mpr hrs)) hh

theorem early (p h b r s : ℝ) (hh : h < 0) (hb : 0 < b) (hrs : s < r) :
    slope p h (-16*b) b r s < 0 := by
  rw [first_direction]
  exact mul_neg_of_pos_of_neg (mul_pos (mul_pos (by norm_num) hb) (sub_pos.mpr hrs)) hh

theorem equal_work (p h b r s : ℝ) (hh : 0 < h) (hb : 0 < b)
    (hp : 15*p < 14*h) (hr : r ≤ 1) (hs : 0 ≤ s) :
    slope p h (-b) b r s < 0 := by
  have hw : 0 ≤ h * (1-r+16*s) := mul_nonneg hh.le (by linarith)
  have eq : slope p h (-b) b r s = (2*b) * (15*p - 14*h - h * (1-r+16*s)) := by
    unfold slope
    ring
  rw [eq]
  exact mul_neg_of_pos_of_neg (by linarith) (by linarith)

theorem mismatch (p h b r s S k : ℝ) (hh : 0 < h) (hb : 0 < b) (hrs : s < r)
    (hS : 0 < S) (hk : 0 ≤ k) :
    0 < S + k * slope p h (-16*b) b r s :=
  add_pos_of_pos_of_nonneg hS (mul_nonneg hk (late p h b r s hh hb hrs).le)

assert_no_sorry first_direction
assert_no_sorry late
assert_no_sorry early
assert_no_sorry equal_work
assert_no_sorry mismatch
end OPH.ReciprocalSeam.Optical
