import Lean.Elab.Tactic.Omega

/-!
Local accounting on a causally closed prefix. Counts exclude the permanent
resident. The README identifies deleted issues with a prefix of the payer's
cyclic stack and pairs both endpoints of each deleted internal ticket.
-/
namespace LevelIndexedRepair.CollectiveCurrent

/-- Every prefix left after deleting the reference quota fits its own budget. -/
theorem residualLegal (baseline grant referenceArrivals matched arrivals paid quota : Nat)
    (hquota : quota = baseline + referenceArrivals)
    (hmatch : matched ≤ referenceArrivals)
    (hstock : paid ≤ baseline + grant + matched + arrivals) :
    paid - quota ≤ grant + arrivals := by omega

/-- Every next marked issue has at least one residual unit before the issue. -/
theorem nextIssueFunded (baseline grant referenceArrivals matched arrivals paid quota : Nat)
    (hquota : quota = baseline + referenceArrivals)
    (hmatch : matched ≤ referenceArrivals) (hnext : quota ≤ paid)
    (hstock : paid + 1 ≤ baseline + grant + matched + arrivals) :
    paid - quota < grant + arrivals := by omega

/-- If one mode is occupied on a cut with total one, there is no second
occupied mode and collection cannot previously have occurred. -/
theorem uniqueOnCut (here elsewhere collected : Nat)
    (htotal : here + elsewhere + collected = 1) (hlive : 0 < here) :
    here = 1 ∧ elsewhere = 0 ∧ collected = 0 := by omega

end LevelIndexedRepair.CollectiveCurrent
