import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Two pairs on the five-home follow-up. The contact and calibration
checks are separate finite premises supplied by strand_motion.py. -/
namespace ReciprocalSeamV4.StrandMotion
open Finset

/-- Oriented volume from the first three displacement rows. -/
noncomputable def det (a b c d e f g h i : ℝ) : ℝ :=
  a * (e*i-f*h) - b * (d*i-f*g) + c * (d*h-e*g)

/-- Vertical exchange followed by a split and a second transverse
step. The size of the intermediate depth cancels in each determinant. -/
theorem three (a b h u v : ℝ) (ha : 0 < a) (hb : 0 < b) (hh : 0 < h) :
    0 < det 0 0 h (a/2) (b/2) u 0 b 0 ∧
    det 0 0 (-h) (-a/2) (-b/2) v 0 (-b) 0 < 0 ∧
    0 < det 0 0 (2*h) a b (u-v) 0 (2*b) 0 := by
  have p : 0 < a*b*h := by positivity
  unfold det
  constructor
  · linarith
  constructor <;> linarith

/-- The velocity determinant times the durations equals the determinant
of the positions relative to the first stop. No common gap is required. -/
theorem velocities (a b c d e f g h i r s t : ℝ) :
    det (r*a) (r*b) (r*c) (r*a+s*d) (r*b+s*e) (r*c+s*f)
        (r*a+s*d+t*g) (r*b+s*e+t*h) (r*c+s*f+t*i) =
    r*s*t*det a b c d e f g h i := by
  unfold det
  ring

/-- Five one-bit tests on distinct copies. A plane through the launch
can take at most two assigned groups. The inequality holds for every
matching, with an arbitrary plane for each path. -/
theorem any_matching {α : Type*} (s : Finset α) (p hits outside : α → ℝ)
    (positive : ∀ x ∈ s, 0 ≤ p x) (mass : ∑ x ∈ s, p x = 1)
    (flag : ∀ x ∈ s, outside x = 0 ∨ outside x = 1)
    (upper : ∀ x ∈ s, hits x ≤ 5)
    (planar : ∀ x ∈ s, outside x = 0 → hits x ≤ 2) :
    ∑ x ∈ s, p x * hits x ≤ 2 + 3 * ∑ x ∈ s, p x * outside x := by
  calc
    _ ≤ ∑ x ∈ s, (p x * 2 + 3 * (p x * outside x)) := by
      refine sum_le_sum fun x hx => ?_
      rcases flag x hx with h | h
      · have e := mul_le_mul_of_nonneg_left (planar x hx h) (positive x hx)
        rw [h, mul_zero, mul_zero, add_zero]
        exact e
      · have e := mul_le_mul_of_nonneg_left (upper x hx) (positive x hx)
        rw [h, mul_one]
        linarith
    _ = _ := by rw [sum_add_distrib, ← sum_mul, ← Finset.mul_sum, mass, one_mul]

/-- Bound for an arbitrary preparation supported on BC/AD. -/
theorem unseen_orders (s p : ℝ) (cover : s ≤ 2+3*p)
    (cert : 241/100 < s) : 41/300 < p := by linarith

/-- The smaller simulated score, rounded down. -/
theorem counts (s p : ℝ) (cover : s ≤ 2+3*p)
    (cert : 42445900/16777216 - 5*(491/1000000) ≤ s) :
    1758/10000 < p := by linarith

/-- On a single scalar axis, polarization of recorded squared ranges.
Apply to each component, and then to differences from the opening. -/
theorem ranges (a b c d : ℝ) :
    ((a-d)^2+(b-c)^2-(a-c)^2-(b-d)^2)/2 = (a-b)*(c-d) := by ring

/-- In the four-arm reading F, the two separate size terms cancel.
The internal echo product in D contributes the additional Gram term. -/
theorem echoes (a b c d x y u v : ℝ) :
    let F := fun p q r s : ℝ => (p-q)^2+9/4*(r^2+s^2)
    let D := fun p q r s : ℝ => F p q r s - 9/2*r*s
    (D a d x v+D b c y u-D a c x u-D b d y v)/2 =
      (a-b)*(c-d) + 9/4*(x-y)*(u-v) := by
  dsimp
  ring

assert_no_sorry ranges
assert_no_sorry echoes
assert_no_sorry three
assert_no_sorry velocities
assert_no_sorry any_matching
assert_no_sorry unseen_orders
assert_no_sorry counts
end ReciprocalSeamV4.StrandMotion
