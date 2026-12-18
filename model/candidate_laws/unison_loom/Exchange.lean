import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Consequences for repeated comparisons. The observations, phase enclosures,
cosmological reading, trace bounds and statistical tests are separate. -/
namespace Loom.Exchange

/-- Two independent analysers on one stationary interval. -/
theorem calibration {a b c d x y : ℝ} (det : a*d-b*c ≠ 0)
    (p : a*x+b*y=0) (q : c*x+d*y=0) : x=0 ∧ y=0 := by
  constructor
  · apply (mul_eq_zero.mp (show (a*d-b*c)*x=0 by
      linear_combination d*p-b*q)).resolve_left det
  · apply (mul_eq_zero.mp (show (a*d-b*c)*y=0 by
      linear_combination a*q-c*p)).resolve_left det

/-- A lower bound on the clock makes the date offset nondecreasing. -/
theorem dates {a u t x y : ℝ} (phase : a ≤ u)
    (age : u ≤ t) (window : t=a+y-x) : x ≤ y := by linarith

theorem along {H : Type*} (R : H → H → Prop) (f : H → ℝ)
    (step : ∀ i j, R i j → f i ≤ f j) {i j : H}
    (path : Relation.ReflTransGen R i j) : f i ≤ f j := by
  induction path with
  | refl => exact le_rfl
  | tail _ edge ih => exact ih.trans (step _ _ edge)

/-- With a return path, the elapsed proper time must fill the available
duration. A positive separation is then impossible. -/
theorem close {a u t x y r : ℝ} (phase : a ≤ u)
    (age : u ≤ t) (window : t=a+y-x) (back : y ≤ x)
    (travel : u^2 + r^2 ≤ t^2) : r=0 := by
  have h : u=t := by linarith
  rw [h] at travel
  nlinarith [sq_nonneg r]

/-- Two journeys with arbitrary division of elapsed time. -/
theorem reciprocal {u v x y r : ℝ} (pos : 0 ≤ x) (nonneg : 0 ≤ y)
    (left : u^2+r^2 ≤ x^2) (right : v^2+r^2 ≤ y^2)
    (total : x+y=2) : (u+v)^2 + 4*r^2 ≤ 4 := by
  have h := mul_le_mul left right (by positivity) (sq_nonneg _)
  have j : (u*v+r^2)^2 ≤ (x*y)^2 := by
    nlinarith [sq_nonneg (r*(u-v))]
  have k : u*v+r^2 ≤ x*y := by nlinarith [mul_nonneg pos nonneg]
  nlinarith [congrArg (fun z : ℝ => z^2) total]

/-- A late m-period window is no faster in optical length per period
than F times the preceding average over l periods. -/
theorem fraction {l m F b before after : ℝ}
    (h : 0 < l+F*m) (nonneg : 0 ≤ F*m)
    (budget : before+after ≤ b) (late : l*after ≤ F*m*before) :
    after ≤ (F*m/(l+F*m))*b := by
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ h).mpr
  nlinarith [mul_le_mul_of_nonneg_left budget nonneg]

/-- A first outward signal and two late opposed signals. The two
clocks can have different periods and offsets, and all delays may vary. -/
theorem range {d c x y u v A B : ℝ} (first : c+d ≤ 1)
    (outward : d ≤ x-v) (inward : d ≤ u-y)
    (D : x-y ≤ A) (C : u-v ≤ B*c) (hb : 0 ≤ B) :
    d ≤ (A+B)/(2+B) := by
  apply (le_div_iff₀ (by linarith : 0 < 2+B)).mpr
  nlinarith [mul_le_mul_of_nonneg_left first hb]

/-- The two-write comparison of homes 313 and 318. -/
theorem example313 {d k B : ℝ} (nonneg : 0 ≤ d)
    (cap : k ≤ B*d^2) (area : B ≤ 189)
    (h : d ≤ ((2/159)+(2/155))/(2+2/155)) : k < 31/1000 := by
  have h' : d ≤ 1266/100000 := by linarith
  have q := mul_le_mul_of_nonneg_right area (sq_nonneg d)
  nlinarith [mul_le_mul h' h' nonneg (by norm_num)]

assert_no_sorry calibration
assert_no_sorry dates
assert_no_sorry along
assert_no_sorry close
assert_no_sorry reciprocal
assert_no_sorry fraction
assert_no_sorry range
assert_no_sorry example313
end Loom.Exchange
