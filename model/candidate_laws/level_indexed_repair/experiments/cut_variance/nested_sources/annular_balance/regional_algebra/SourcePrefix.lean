import Lean.Elab.Tactic.Omega
import Mathlib.Util.AssertNoSorry

namespace OPH.RegionalSourcePrefix

/-- Only the grant and recorded receipts can pay for a new issue. -/
theorem positive_requires_grant (grant issued received spare : Nat)
    (budget : spare + issued = grant + received) (yes : received < issued) :
    0 < grant := by omega

/-- A completed preparation restores the resident and consumes the surplus. -/
theorem cleared_witness (grant issued received : Nat)
    (budget : 0 + issued = grant + received) :
    received < issued ↔ 0 < grant := by omega

/-- Retaining a smaller region's detector retains the distinction it makes. -/
theorem retained_distinction {Small Large : Type*}
    (read : Large → Small) (x y : Large) (separate : read x ≠ read y) : x ≠ y := by
  exact fun h => separate (congrArg read h)

assert_no_sorry positive_requires_grant
assert_no_sorry cleared_witness
assert_no_sorry retained_distinction
end OPH.RegionalSourcePrefix
