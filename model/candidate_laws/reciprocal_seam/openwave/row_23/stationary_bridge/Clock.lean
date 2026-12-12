import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The measured mixture has weights t, 1-2t, t. The scale k is the
clock difference 2 sinh(s/2), and v is in links per comparison. -/
namespace ReciprocalSeam.StationaryBridge

theorem dephase {t c x y z : ℝ} (mixture : t*(2-2*c)=1)
    (line : z+x=2*c*y) : t*x+(1-2*t)*y+t*z=0 := by
  nlinarith only [congrArg (fun r : ℝ => r*t) line,
    congrArg (fun r : ℝ => r*y) mixture]

theorem radius {d c v r : ℝ} (width : 2*r^2=d)
    (speed : d*(1-c)=v^2) : r^2*(2-2*c)=v^2 := by
  rw [← width] at speed
  nlinarith only [speed]

theorem threshold {r v k fraction : ℝ}
    (hr : 0 < r) (hv : 0 < v) (hk : 0 ≤ k)
    (gain : fraction*(v^2+(r*k)^2)=v^2) :
    1/2 < fraction ↔ r*k < v := by
  have h : 0 < v^2+(r*k)^2 := add_pos_of_pos_of_nonneg (pow_pos hv _) (sq_nonneg _)
  rw [← mul_lt_mul_iff_left₀ h,gain]
  have hn : 0 ≤ r*k := mul_nonneg hr.le hk
  constructor
  · intro a
    by_contra! b
    nlinarith only [a,mul_nonneg (sub_nonneg.mpr b) (add_nonneg hn hv.le)]
  · intro a
    nlinarith only [mul_pos (sub_pos.mpr a) (add_pos_of_pos_of_nonneg hv hn)]

assert_no_sorry dephase
assert_no_sorry radius
assert_no_sorry threshold
end ReciprocalSeam.StationaryBridge
