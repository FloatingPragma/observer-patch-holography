import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.ExposureBlocks

/-- At a maximum coordinate of a normalized null vector of the proposed
two-reader matrix, its row vanishes. The actual row has known diagonal margin.
A uniform error allowance must cover at least one third of that margin. -/
theorem error_at_maximum (a b c A B C x y z e : ℝ)
    (hx : |x| = 1) (hy : |y| ≤ 1) (hz : |z| ≤ 1)
    (ha : |a-A| ≤ e) (hb : |b-B| ≤ e) (hc : |c-C| ≤ e)
    (nullrow : A*x+B*y+C*z = 0) :
    |a| - |b| - |c| ≤ 3*e := by
  have bound (t u : ℝ) (hu : |u| ≤ 1) : |t*u| ≤ |t| := by
    rw [abs_mul]
    simpa using mul_le_mul_of_nonneg_left hu (abs_nonneg t)
  have h0 : a*x = ((a-A)*x+(b-B)*y+(c-C)*z)-(b*y+c*z) := by
    linarith only [nullrow]
  have h1 : |a*x| ≤ |(a-A)*x+(b-B)*y+(c-C)*z| + |b*y+c*z| := by
    conv_lhs => rw [h0]
    exact abs_sub _ _
  have he : |a*x| = |a| := by rw [abs_mul,hx,mul_one]
  rw [he] at h1
  linarith only [h1, abs_add_le ((a-A)*x+(b-B)*y) ((c-C)*z),
    abs_add_le ((a-A)*x) ((b-B)*y), abs_add_le (b*y) (c*z),
    bound (a-A) x hx.le, bound (b-B) y hy, bound (c-C) z hz,
    bound b y hy, bound c z hz, ha, hb, hc]

assert_no_sorry error_at_maximum
end OPH.ExposureBlocks
