import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace OPH.TriangleClocks

/-- Pair two oppositely ordered comparisons. Durations may include any
nonnegative relay waits. The two observers need no common clock origin. -/
theorem paired_window (A B oA oB a b u v w delay : ℝ)
    (outward : A*a+oA+delay ≤ B*(b+w)+oB)
    (inward : B*v+oB+delay ≤ A*(u+w)+oA) :
    A*(a-u)+B*(v-b)+2*delay ≤ (A+B)*w := by
  linarith only [outward,inward]

/-- Two supported lines from opening 1503, placement zero. Normalization
divides physical durations by the sum of the two proposed bin durations. -/
theorem held_width (r w delay : ℝ)
    (first : 35-58*r+2*delay ≤ w) (second : 144*r-79+2*delay ≤ w) :
    (229/101 : ℝ)+2*delay ≤ w := by linarith

/-- A count discrepancy bounded independently of the dose yields a
finite relative-error interval for the recorded mean. -/
theorem count_error (count dose rate error : ℝ) (n : 0 < dose)
    (band : |count-dose*rate| ≤ error) :
    |count/dose-rate| ≤ error/dose := by
  rw [show count/dose-rate = (count-dose*rate)/dose by field_simp [ne_of_gt n]]
  rw [abs_div, abs_of_pos n]
  exact div_le_div_of_nonneg_right band n.le

/-- For a local Euclidean triangle, x,y,z are the semiperimeter minus
each side, in cyclic order. P=2(x+y+z). Heron's formula gives A²=sxyz.
This exact algebraic form proves P⁴ ≥ 432 A². -/
theorem heron_cap (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    432*((x+y+z)*x*y*z) ≤ (2*(x+y+z))^4 := by
  have aux (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
      27*a*b*c ≤ (a+b+c)^3 := by
    have cert : (a+b+c)^3-27*a*b*c =
        (a+b+c)*((a-b)^2+(b-c)^2+(c-a)^2)/2 +
        (a*(b-c)^2 + b*(c-a)^2 + c*(a-b)^2)*3 := by ring
    have h1 := mul_nonneg (show 0 ≤ a+b+c by linarith)
      (show 0 ≤ (a-b)^2+(b-c)^2+(c-a)^2 by positivity)
    nlinarith only [cert,h1,mul_nonneg ha (sq_nonneg (b-c)),
        mul_nonneg hb (sq_nonneg (c-a)),mul_nonneg hc (sq_nonneg (a-b))]
  have bound := mul_le_mul_of_nonneg_left (aux x y z hx hy hz)
    (show 0 ≤ x+y+z by positivity)
  linarith only [show 16*((x+y+z)*(27*x*y*z)) ≤ 16*((x+y+z)*(x+y+z)^3) by linarith,
    show (2*(x+y+z))^4 = 16*((x+y+z)*(x+y+z)^3) by ring,
    show 432*((x+y+z)*x*y*z) = 16*((x+y+z)*(27*x*y*z)) by ring]

/-- At an opening where the maximum permitted area decreases by at least δ,
the mean unused area on the even preparations must exceed that on the odd
preparations by the required physical contrast plus δ. -/
theorem area_slack (capOdd capEven areaOdd areaEven delta target : ℝ)
    (measured : capOdd - capEven ≤ -delta)
    (stationarity : target = areaOdd - areaEven) :
    target + delta ≤ (capEven - areaEven) - (capOdd - areaOdd) := by
  linarith

end OPH.TriangleClocks
