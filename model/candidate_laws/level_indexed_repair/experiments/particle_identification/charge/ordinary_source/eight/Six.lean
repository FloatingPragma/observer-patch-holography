import Lean

namespace GroundedPassage

/-- Consecutive deposits at a. Counts aU, aP, aQ are its three outgoing
payments. Each other neighbour gives at least one return per three receipts.
If u never pays b, at most two u issues occur, and two include a return to a. -/
theorem six_forces_payment
    (aU aP aQ rU rP rQ uB : Nat)
    (budget : 6 + rU + rP + rQ ≤ aU + aP + aQ)
    (cyclicP : aP ≤ aU + 1) (cyclicQ : aQ ≤ aU + 1)
    (returnP : aP ≤ 3 * rP + 2) (returnQ : aQ ≤ 3 * rQ + 2)
    (visitU : uB = 0 → aU ≤ 2)
    (returnU : uB = 0 → 2 ≤ aU → 1 ≤ rU) : 0 < uB := by
  by_cases noB : uB = 0
  case neg => omega
  have bound := visitU noB
  have twice : aU = 2 := by omega
  have refund := returnU noB (by omega)
  have p : aP ≤ 2 + rP := by omega
  have q : aQ ≤ 2 + rQ := by omega
  omega

end GroundedPassage
