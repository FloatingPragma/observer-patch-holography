import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.FlightBins

/-- All four sources prefer their next destination over the preceding one.
    Variables x,y,z,w are the arbitrary reciprocal times on consecutive edges.
    Variables a,b,c,d are the four stationary destination lags. -/
theorem cycle (x y z w a b c d : ℝ)
    (bc : x+b < w+d) (be : y+c < x+a)
    (de : z+d < y+b) (cd : w+a < z+c) : False := by
  linarith

/-- Even an arbitrary monotone detector response for each source suffices.
    The response arguments are remaining times before its common test. -/
theorem order (F : ℝ → ℝ) (mono : Monotone F)
    (a b t g h : ℝ) (hg : 0 < g) (gain : g ≤ 370*h)
    (hp : 0 ≤ F (t-b)) (ratio : 370*h*F (t-b) < g*F (t-a)) : a < b := by
  by_contra fail
  have p : t-a ≤ t-b := by linarith
  have h₁ := mul_le_mul_of_nonneg_left (mono p) hg.le
  have h₂ := mul_le_mul_of_nonneg_right gain hp
  linarith

private theorem roots (u v : ℝ) (hv : 0 ≤ v) (h : u^2 ≤ v^2) : u ≤ v := by
  by_contra bad
  have t : v < u := lt_of_not_ge bad
  have z := mul_pos (sub_pos.mpr t) (show 0 < u+v by linarith)
  nlinarith

/-- sqrt(c²+x²)+sqrt(c²+y²) ≤ sqrt(c²+(x+y)²)+c. -/
theorem convex (c x y u v k : ℝ) (hc : 0 ≤ c) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (hk : 0 ≤ k)
    (hu : u^2 = c^2+x^2) (hv : v^2 = c^2+y^2)
    (hs : k^2 = c^2+(x+y)^2) : u+v ≤ k+c := by
  have p : u*v ≤ c*k+x*y := by
    apply roots _ _ (add_nonneg (mul_nonneg hc hk) (mul_nonneg hx hy))
    have h : (c*k+x*y)^2-(u*v)^2 = 2*c*x*y*(c+k) := by
      rw [mul_pow u v, hu, hv]
      linear_combination c^2 * hs
    have h₀ := mul_nonneg (mul_nonneg (mul_nonneg
      (mul_nonneg (show (0:ℝ) ≤ 2 by norm_num) hc) hx) hy) (add_nonneg hc hk)
    linarith
  exact roots _ _ (add_nonneg hk hc) (by nlinarith)

/-- The two measured orders require more than a quarter of the geometric
    discrepancy in uniform, direction-specific range error. -/
theorem slack (l b u v s t e : ℝ)
    (be : l+t-e < u+s+e) (cd : b+s-e < v+t+e) :
    l+b-u-v < 4*e := by linarith

assert_no_sorry cycle
assert_no_sorry order
assert_no_sorry convex
assert_no_sorry slack

end ReciprocalSeamV4.FlightBins
