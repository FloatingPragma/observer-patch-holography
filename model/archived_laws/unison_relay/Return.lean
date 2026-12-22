import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
At the selected fourth write, home 14 first meets 10. Its outgoing load
is one or two. If home 5 was first at 19, that home has one or zero.
This certificate conditions on the stated predecessor slots and the
three fresh fair offers. The records and the probability at 5 are inputs.
-/

namespace UnisonRelay.Return
noncomputable section

/-- The lower-home winners on 10–14, 5–19 and 14–19.
Compare the available total and the actual after-load at home 14. -/
def sends (plus a b c : Bool) : ℕ :=
  let x := if a then 1 else 2
  let y := if plus || b then 0 else 1
  x - ((x+y+(if c then 1 else 0))/2)

def count (s : Bool) : ℕ :=
  sends s false false false + sends s false false true +
  sends s false true false + sends s false true true +
  sends s true false false + sends s true false true +
  sends s true true false + sends s true true true

theorem all_eight : count true = 6 ∧ count false = 4 := by decide

theorem monotone (a b c : Bool) :
    sends false a b c ≤ sends true a b c ∧ sends true a b c ≤ 1 := by
  cases a <;> cases b <;> cases c <;> decide

def chance (p : ℝ) : ℝ := p * (count true : ℝ)/8 + (1-p) * (count false : ℝ)/8

theorem conditional (p : ℝ) : chance p = 1/2 + p/4 := by
  unfold chance
  rw [all_eight.1, all_eight.2]
  push_cast
  ring

/-- If the common opening and loop supply the same baseline, the
conditional expected closing contrast does not depend on that baseline. -/
theorem meter (p q base : ℝ) :
    (base - chance q) - (base - chance p) = (p-q)/4 := by
  rw [conditional, conditional]
  ring

assert_no_sorry all_eight
assert_no_sorry monotone
assert_no_sorry conditional
assert_no_sorry meter

end
end UnisonRelay.Return
