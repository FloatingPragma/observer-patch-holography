import Mathlib.Data.Real.Basic
import Lean.Elab.Tactic.Omega
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Stop support at three opposite-bank pairs on the open 1235 tree. -/
namespace ReciprocalSeamV4.PaceLight

/-- With 12=0, 23=1, record whether outer directions coincide. -/
def word (x y z : Fin 3) : Bool × Bool × Bool :=
  (decide (x = 0), decide (y = 1), decide (x = z))

/-- Only one proper spine remains for the measured word. -/
theorem decode (x y z : Fin 3) (h : x ≠ y)
    (m : word x y z = (true,false,true)) :
    x = 0 ∧ y = 2 ∧ z = 0 := by
  simp [word] at m
  omega

theorem observed : word 0 2 0 = (true, false, true) := by decide

/-- Crossed arms have equal sums of nuisance offsets. Four measurements
    in one bin imply a bound on the difference in travel time. -/
theorem tie (s l a b c d u v : ℝ)
    (p : a+c+l ≤ v) (q : u ≤ a+d+s)
    (r : u ≤ b+c+s) (t : b+d+l ≤ v) :
    l - s ≤ v - u := by linarith

/-- Squared ranges on a three-step path with repeated versus
    distinct outer directions, in the cyclic unit Gram. -/
theorem split (g : ℝ) (hg : -1 < g) : 3 + 2*g < 5 + 4*g := by linarith

/-- Reciprocal averaging absorbs arbitrary clock origins. A single
positive speed and nonnegative endpoint costs cannot fit these bins. -/
theorem three (s x y z a b c d : ℝ)
    (pos : 0 < s) (short : z < x+y)
    (early : s*x+a+c ≤ 1) (other : s*y+b+d ≤ 1)
    (late : 2 < s*z+a+b) : c+d < 0 := by
  linarith [mul_lt_mul_of_pos_left short pos]

assert_no_sorry three
assert_no_sorry decode
assert_no_sorry observed
assert_no_sorry tie
assert_no_sorry split

end ReciprocalSeamV4.PaceLight
