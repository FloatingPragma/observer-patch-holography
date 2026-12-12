import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Calibrations cancel in a double pass through a common field. -/
namespace ReciprocalSeam.Pair
set_option autoImplicit false

/-- Equal charges let the two pass factors be evaluated in the same
order algebra. No sharp value or distribution is required. -/
theorem common {R : Type*} [CommSemiring R] (a r x y : R) :
    (r*(a*x), a*(r*y))=((a*r)*x,(a*r)*y) := by
  ext <;> ring

/-- The protected and attenuated colour frequencies bound the
common balance, in units of the starting code population. -/
theorem limit {b s : ℝ} (other : b/2 ≤ s/2) : b ≤ s := by
  linarith

/-- A fresh environment has a strict transverse gap. -/
theorem fresh {s m : ℝ} (nonnegative : 0 ≤ m) (gap : m < s) :
    0 < (s^2-m^2)/16 := by
  have h := mul_pos (sub_pos.mpr gap) (show 0<s+m by linarith)
  linarith

/-- Conditional selection on a parked field changes the next success
frequency by variance divided by the first success frequency. -/
theorem repeat_gap {s v r : ℝ} (hs : 0 < s) (hv : 0 < v)
    (second : s*r=s^2+v) : s < r := by
  apply lt_of_mul_lt_mul_left _ hs.le
  linarith

/-- Binary coherent program with blank amplitude c, orthogonal
weight p. Each dark effect has zero blank row and column, and
residual acceptance no greater than one. -/
theorem dark_bound {p e : ℝ} (hp : 0 ≤ p) (he : e ≤ 1) : p*e ≤ p := by
  linarith [mul_le_mul_of_nonneg_left he hp]

assert_no_sorry common
assert_no_sorry limit
assert_no_sorry fresh
assert_no_sorry repeat_gap
assert_no_sorry dark_bound
end ReciprocalSeam.Pair
