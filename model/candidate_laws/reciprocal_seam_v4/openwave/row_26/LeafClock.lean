import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local calibration in the one-mark sector. The full-rank test on
the registered guide is in test_leaf_clock.py. -/

namespace ReciprocalSeam.LeafClock

noncomputable section

abbrev Amp := ℝ × ℝ

def pop (a : Amp) := a.1^2 + a.2^2
def re (a b : Amp) := a.1*b.1 + a.2*b.2
def im (a b : Amp) := a.1*b.2 - a.2*b.1
def odd (a b : Amp) := ((a.1-b.1)^2 + (a.2-b.2)^2)/2
def turn (a b : Amp) : Amp :=
  ((a.1+a.2+b.1-b.2)/2,(a.2-a.1+b.1+b.2)/2)

def miss (a b : Amp) (x y : ℝ) : ℝ :=
  let c := turn a b
  (c.1 - (x*a.1-y*a.2))^2 + (c.2 - (x*a.2+y*a.1))^2

/-- The adjacent contact and two local sightings recover both quadratures.
Use the post-turn population, even if the input is changing. -/
theorem oriented (a b : Amp) :
    let c := turn a b
    2*re a c = pop a + pop c - odd a b ∧
    2*im a c = pop b - pop c - odd a b := by
  dsimp [turn, re, im, pop, odd]
  constructor <;> ring

/-- All observables on the right are terminal rates on fresh copies. -/
theorem mismatch (a b : Amp) (x y : ℝ) (unit : x^2 + y^2 = 1) :
    miss a b x y =
    pop a + pop (turn a b) - x*(pop a + pop (turn a b) - odd a b) -
    y*(pop b - pop (turn a b) - odd a b) := by
  dsimp [miss, turn, pop, odd]
  linear_combination (a.1^2+a.2^2)*unit

/-- A cosine alone cannot give the orientation of this clock. -/
theorem recover (a b : Amp) (x y : ℝ)
    (stationary : pop (turn a b) = pop a)
    (cx : re a (turn a b) = x * pop a)
    (cy : im a (turn a b) = y * pop a) :
    2*(1-x)*pop a = odd a b ∧
    2*y*pop a = pop b - pop a - odd a b := by
  constructor
  · linear_combination -(oriented a b).1 - stationary + 2*cx
  · linear_combination (oriented a b).2 - stationary - 2*cy

/-- Addressed phase settings on the second colour provide the two
directions absent from every active comparison on a steady input. -/
theorem late (x y u v : ℝ) (hu : u = -7*x+y) (hv : v = -4*x+2*y) :
    x = (v-2*u)/10 ∧ y = (7*v-4*u)/10 := by
  rw [hu, hv]
  constructor <;> ring

assert_no_sorry oriented
assert_no_sorry mismatch
assert_no_sorry recover
assert_no_sorry late

end

end ReciprocalSeam.LeafClock
