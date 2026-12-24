import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Local clocks on measured charge routes.
Each time placement below is a hypothesis about the readings. -/
namespace Spindle.CausalClock

/-- A nested out-and-back route gains one boundary at every intermediate
home, plus that home's additional waits. The order bit cancels. -/
theorem nest (a b c d k u v w order : ℤ) (outward : b - a = order + u)
    (inward : d - c = 1 - order + v) (inner : c - b = k + w) :
    d - a = (k + 1) + (u + w + v) := by
  linarith

/-- A late send by i must precede receipt at j. An earlier send by j
must precede receipt at i. The two origins need not agree. -/
theorem two_windows (a b p q k l : ℝ)
    (late : a + (k - 1) * p < b + k * q)
    (early : b + (l - 1) * q < a + l * p) :
    (k - l - 1) * p < (k - l + 1) * q := by
  linarith

/-- In a static exterior at area radii R, 2R let x = 2 mu / R. Here
r is the coordinate period ratio of inner to outer under equal
proper ticks. All clock and exterior identifications are explicit. -/
theorem exterior (a b p q r x : ℝ) (hq : 0 < q) (hr : 0 < r)
    (periods : p = r * q) (early : b < a + p) (late : a + 165*p < b + 166*q)
    (outside : x < 1) (staticLaw : (2 - 2*x) * r^2 = 2 - x) :
    3527 * x < 165 := by
  have rate : 82*r < 83 := by
    by_contra! h
    have := mul_le_mul_of_nonneg_right h hq.le
    linarith
  have squares : (82*r)^2 < 83^2 := by
    nlinarith [mul_pos (sub_pos.mpr rate) (show 0 < 83 + 82*r by linarith)]
  have := mul_lt_mul_of_pos_left squares (show 0 < 2 - 2*x by linarith)
  linarith

/-- A positive duration exists between the opens and closes on
every path if the proposed potential supplies the stated slack. -/
theorem allowance (b rate start finish h : ℝ) (nonneg : 0 ≤ b)
    (dual : start + h ≤ finish + rate) (limited : b*rate < 1) :
    b*start + b*h - 1 < b*finish := by
  linarith [mul_le_mul_of_nonneg_left dual nonneg]

/-- Four recorded paths on L2-111093 eliminate all four offsets. -/
theorem four_paths (b a c d e : ℝ)
    (h₁ : a + 26*b - 1 < c) (h₂ : c + 3*b - 1 < d)
    (h₃ : d + 18*b - 1 < e) (h₄ : e + 6*b - 1 < a) :
    53*b < 4 := by
  linarith

/-- A common appointment in each of two pairs of writes bounds the drift
of their closing times even for changing periods. Use both orientations. -/
theorem drift (a b c d m : ℝ) (early : b - a < m) (late : c - d < m) :
    (c - a) - (d - b) < 2*m := by linarith

/-- At most w writes for the two legs together. v bounds projected speed
on both legs. The turnaround may consume arbitrary nonnegative time. -/
theorem flight (a b w v d : ℝ) (speed : 0 ≤ v) (window : a + b ≤ w)
    (outbound : d ≤ v*a) (reply : d ≤ v*b) : 2*d ≤ v*w := by
  linarith [mul_le_mul_of_nonneg_left window speed]

/-- The two clock and distance bounds in the 238 to 228 comparison are
in millionths of the field radius. The numerical bounds are external. -/
theorem too_far (a b v : ℝ) (speed : 0 ≤ v) (kg : v ≤ 120250)
    (window : a + b ≤ 7) (outbound : 527613 ≤ v*a) (reply : 527613 ≤ v*b) :
    False := by
  linarith [flight a b 7 v 527613 speed window outbound reply]

/-- Under the same speed calibration, localization of both stations
on a shell of fractional radius r would have to move inward. -/
theorem shell (a b v r : ℝ) (speed : 0 ≤ v) (kg : v ≤ 120250)
    (window : a + b ≤ 7)
    (outbound : 527613*r ≤ v*a) (reply : 527613*r ≤ v*b) :
    1000*r < 798 := by
  linarith [flight a b 7 v (527613*r) speed window outbound reply]

assert_no_sorry nest
assert_no_sorry two_windows
assert_no_sorry exterior
assert_no_sorry allowance
assert_no_sorry four_paths
assert_no_sorry drift
assert_no_sorry flight
assert_no_sorry too_far
assert_no_sorry shell
#print axioms too_far
#print axioms shell
#print axioms exterior
#print axioms four_paths
end Spindle.CausalClock
