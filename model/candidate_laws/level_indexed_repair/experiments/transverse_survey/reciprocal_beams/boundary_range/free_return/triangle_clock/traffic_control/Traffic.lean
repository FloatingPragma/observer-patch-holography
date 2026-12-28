import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.ReceiptTraffic

/-- A neighbour has paid q full turns and a remainder r. The distinguished
door occurs k times in the remainder (zero or one on an ordinary rotor). -/
theorem remainder_only (q r k : ℤ) :
    3*(q+k)-(3*q+r) = 3*k-r := by ring

/-- Each neighbour has one door toward the owner. There are no contacts
between neighbours. All counts are changes within the observed window.
Storage is the change in spendable stock, which may have either sign. -/
theorem local_clock_balance
    (degree receives issues innerGrants outerGrants innerStock outerStock
      fromOutside paidByNeighbors discrepancy : ℤ)
    (center : issues = receives + innerGrants - innerStock)
    (near : paidByNeighbors = fromOutside + issues + outerGrants - outerStock)
    (door : discrepancy = degree*receives - paidByNeighbors) :
    (degree-1)*receives =
      fromOutside + discrepancy + innerGrants + outerGrants - (innerStock+outerStock) := by
  rw [door, near, center]
  ring

/-- A closed three-door star returns the total admissions to its four homes.
External donors may have arbitrary strengths and schedules. -/
theorem closed_star_decoder
    (receives fromOutside discrepancy admitted : ℤ)
    (balance : 2*receives = fromOutside + discrepancy + admitted) :
    2*receives - fromOutside - discrepancy = admitted := by linarith

/-- The centered potential on a home's three directions sums to zero in a
complete turn. Its integral can therefore be represented by one trit. -/
theorem centered_door_cycle (a b c : ℤ) :
    (3*a-(a+b+c))+(3*b-(a+b+c))+(3*c-(a+b+c)) = 0 := by ring

end OPH.ReceiptTraffic
