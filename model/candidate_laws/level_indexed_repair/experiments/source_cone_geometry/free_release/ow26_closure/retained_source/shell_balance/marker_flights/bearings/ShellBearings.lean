import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ShellBearings

/-- X and Y denote area times squared transverse sine at B and C.
    NB and NC denote their positive clock rates in one stationary reconstruction. -/
theorem rate_order {X Y NB NC loY hiX : ℝ} (hB : 0 < NB) (hC : 0 < NC)
    (hX : 0 < X) (ray : NC^2 * X = NB^2 * Y)
    (hx : X ≤ hiX) (hy : loY ≤ Y) (margin : hiX < loY) : NB < NC := by
  by_contra! contrary
  have rates : NC^2 ≤ NB^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr contrary) (add_nonneg hB.le hC.le)]
  have left := mul_le_mul_of_nonneg_right rates hX.le
  have right := mul_lt_mul_of_pos_left (lt_of_le_of_lt hx (lt_of_lt_of_le margin hy)) (sq_pos_of_pos hB)
  linarith

/-- A held second ray through the same two shells checks the instrument even
    before the common area ratio or rate ratio is known. The four arguments
    x1,y1,x2,y2 are squared transverse sines, and k is their common multiplier. -/
theorem two_rays {x1 y1 x2 y2 k : ℝ} (first : y1 = k * x1)
    (second : y2 = k * x2) : y1 * x2 = y2 * x1 := by
  rw [first, second]
  ring

assert_no_sorry rate_order
assert_no_sorry two_rays

end ShellBearings
