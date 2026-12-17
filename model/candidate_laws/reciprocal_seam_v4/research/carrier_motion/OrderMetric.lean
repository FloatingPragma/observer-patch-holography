import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Tactic.Module
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.OrderMetric

/-- Two arrivals and one recorded absence bound distance to a segment.
The arbitrary position y and epoch t of the common origin drop out. -/
theorem segment {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (u v w y : E) (a t first missed third : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (hu : t + ‖y - u‖ ≤ first) (hw : t + ‖y - w‖ ≤ third)
    (hv : missed < t + ‖y - v‖) :
    a*(missed-first)+(1-a)*(missed-third) <
      ‖a • u + (1-a) • w - v‖ := by
  have hid : y - v = (a • (y - u) + (1-a) • (y - w)) +
      (a • u + (1-a) • w - v) := by module
  rw [hid] at hv
  have b := norm_add_le (a • (y - u)) ((1-a) • (y - w))
  have hn := sub_nonneg.mpr hb
  rw [norm_smul,norm_smul,Real.norm_eq_abs,Real.norm_eq_abs,
    abs_of_nonneg ha,abs_of_nonneg hn] at b
  linarith [norm_add_le (a • (y - u) + (1-a) • (y - w))
    (a • u + (1-a) • w - v),mul_le_mul_of_nonneg_left hu ha,
    mul_le_mul_of_nonneg_left hw hn]

/-- The perpendicular in the stationary comparison family. -/
theorem projection (a d z : ℝ) (ha : a*(d^2+z^2)=2*z^2) :
    ((a*d)^2+((2-a)*z)^2)*(d^2+z^2)=4*d^2*z^2 := by
  linear_combination (a*(d^2+z^2)-2*z^2)*ha

theorem threshold (d z h : ℝ) (alt : 1 < h)
    (perp : h^2*(d^2+z^2)=4*d^2*z^2) (hd : 0 < d) :
    d^2 < (4*d^2-1)*z^2 := by
  have hp : 0 < d^2+z^2 := by positivity
  have hs : 1 < h^2 := by nlinarith
  linarith [mul_lt_mul_of_pos_right hs hp]

/-- Only one reference interval. Two noncomparabilities and four
dependencies transfer its endpoints with one-sided errors. -/
theorem drift (c c' bL bR aL aR u m w h : ℝ)
    (unit : c'-c=1)
    (early : c'-bL < 3728.00207) (late : bR-c < 3728.00207)
    (left : 1.99946 ≤ aL-bL) (right : 1.99946 ≤ bR-aR)
    (second : 3725.99826 ≤ m-aL) (third : 3725.99826 ≤ aR-w)
    (first : 0.99915 ≤ c'-u)
    (cut : 0.224*(m-u)+0.776*(m-w) < h) :
    0.992084 ≤ h := by
  linarith

/-- In the low part of the family the transverse altitude cannot
reach the lower bound supplied by the local comparison. -/
theorem low (z h : ℝ) (low : 0 ≤ z) (upper : z ≤ 0.5259)
    (alt : h^2=(0.224*1.492)^2+(1.776*z)^2)
    (cut : 0.992084 ≤ h) : False := by
  nlinarith

/-- Alternating dependencies between C and N1 bound intervals on C
without ever assuming a constant local rate. -/
theorem alternating (clock : ℕ → ℝ) (n : ℕ)
    (step : ∀ i < n, 2*0.99915 ≤ clock (i+1) - clock i) :
    n*(2*0.99915) ≤ clock n - clock 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have prev := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    push_cast
    linarith [step n (Nat.lt_succ_self n)]

/-- Two absent relations restrict the slack between the central
readings at 5472 and 5474. -/
theorem slack (early later other : ℝ)
    (a : other-early < 3728.00207) (b : later-other < 3728.00207)
    (c : 7454*0.99915 ≤ later) : -9 < early := by linarith

/-- An absent report at B rejects the whole family even when all
receiver clocks have arbitrary increasing readings. The two
difference-of-squares identities use the fixed stations B and N1. -/
theorem distant (r s q x y t : ℝ) (outside : t + 5468 < r)
    (c0 : 0 < t+r) (c1 : t+r ≤ 1)
    (b : -9+3727.27 < t+s)
    (near : t+q ≤ 1-0.999) (hq : 0 ≤ q)
    (farId : s^2 = r^2+3727.27^2-2*3727.27*x)
    (norm : x^2+y^2 ≤ r^2)
    (nearId : q^2 = r^2+0.53^2+0.847^2-2*(0.53*x+0.847*y)) :
    False := by
  have hr : 2734 < r := by linarith
  have hs : (r+3717.27)^2 < s^2 := by
    nlinarith [show 0 < s-(r+3717.27) by linarith]
  have hx : x < -(0.99*r) := by linarith
  have hy : y < 0.15*r := by
    by_contra! bad
    nlinarith [mul_nonneg (show 0 ≤ -x-0.99*r by linarith)
                  (show 0 ≤ -x+0.99*r by linarith),
      mul_nonneg (show 0 ≤ y-0.15*r by linarith)
                  (show 0 ≤ y+0.15*r by linarith)]
  have hq' : q^2 ≤ (r+0.001)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ r+0.001-q by linarith)
                  (show 0 ≤ r+0.001+q by linarith)]
  linarith

assert_no_sorry segment
assert_no_sorry projection
assert_no_sorry threshold
assert_no_sorry drift
assert_no_sorry low
assert_no_sorry alternating
assert_no_sorry slack
assert_no_sorry distant

end ReciprocalSeamV4.OrderMetric
