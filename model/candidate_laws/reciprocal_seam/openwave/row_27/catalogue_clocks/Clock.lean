import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two locally timed sightings determine a relative label rate, without
separating a fixed signal delay from either observer's choice of origin. -/
set_option autoImplicit false
namespace CatalogueClock

def label (a b d u : ℝ) := a * (u + d) + b

/-- The comparison parameter u can be an index on a common record.
There is no ambient origin or synchronization assumption. -/
theorem rate {a b d f g e u v : ℝ} (ticks : a ≠ 0) (apart : v ≠ u) :
    (label f g e v - label f g e u) / (label a b d v - label a b d u) = f / a := by
  have h : label a b d v - label a b d u = a * (v-u) := by unfold label; ring
  rw [h]
  apply (div_eq_div_iff (mul_ne_zero ticks (sub_ne_zero.mpr apart)) ticks).mpr
  unfold label
  ring

/-- No number of such comparisons separates delay and offset. -/
theorem shift (a b d r u : ℝ) :
    label a (b-a*r) (d+r) u = label a b d u := by
  unfold label
  ring

/-- A delay changing linearly with the sighting label can mimic a
different clock rate on the whole record. -/
theorem drift (a b d r u : ℝ) :
    label a b (d+r*u) u = label (a*(1+r)) (a*d+b) 0 u := by
  unfold label
  ring

/-- The first independent offsets cancel for a fixed real clock signal.
Ranging requires information beyond the comparison of one-way slopes. -/
theorem unique {x y m b n c : ℝ} (apart : x ≠ y)
    (one : m*x+b=n*x+c) (two : m*y+b=n*y+c) :
    m=n ∧ b=c := by
  have h : m*(x-y)=n*(x-y) := by linarith only [one,two]
  have q := mul_right_cancel₀ (sub_ne_zero.mpr apart) h
  rw [q] at one
  exact ⟨q,add_left_cancel one⟩

assert_no_sorry rate
assert_no_sorry shift
assert_no_sorry drift
assert_no_sorry unique
#print axioms rate
#print axioms shift
#print axioms drift
#print axioms unique

end CatalogueClock
