import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Abel

namespace OPH.MamenasVisser.TwoCollectorWork

/-- A supplied store's read telescopes without an intermediate work measurement. -/
theorem three_turns {A : Type*} [AddCommGroup A] (b start a c terminal : A) :
    (((b + (start - a)) + (a - c)) + (c - terminal)) = b + (start - terminal) := by
  abel

/-- Bounds on two individually excited collectors and on the parent drop
    imply positive store expenditure when the joint ledger closes. -/
theorem two_collectors_require_work
    (parent daughter left right maxDrop minLine work : ℝ)
    (dropBound : parent - daughter ≤ maxDrop)
    (firstAbove : minLine ≤ left) (secondAbove : minLine ≤ right)
    (margin : maxDrop < 2 * minLine)
    (balance : parent + work = daughter + left + right) :
    0 < work := by
  linarith

end OPH.MamenasVisser.TwoCollectorWork
