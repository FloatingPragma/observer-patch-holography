/-! A cash comparison on causal cuts of the ordinary service.
The contact lists below contain working destinations in the payer's order.
Keep just those issued tickets that have a matching receipt in the cut to
form 'heard'. Only its separate counts are needed by the neighbours. -/

namespace OPH.SettlementAccounts

/-- 'available' counts the opening and all receipts included at this payer.
'retired' counts actual collector debits. 'budget' repeats the opening
cycle of working doors for the available budget, skipping collector doors.
The two list hypotheses follow by deleting collector issues from the
paid prefix and by matching every recorded receipt to its original issue. -/
structure Account where
  available : Nat
  retired : Nat
  budget : List Nat
  issued : List Nat
  heard : List Nat
  solvent : retired + issued.length ≤ available - 1
  size : budget.length = available - 1 - retired
  order : issued <+: budget
  matched : heard.Sublist issued

/-- Take a prefix of the actual rotor and erase collector doors. A long
enough continuation of the opening word supplies the budget independently.
The continuation is a list of door names and makes no future payments. -/
def fromRotor (available retired : Nat) (working : Nat → Bool)
    (paid rotor heard : List Nat) (legal : paid <+: rotor)
    (retirement : paid.length = retired + (paid.filter working).length)
    (solvent : paid.length ≤ available - 1)
    (long : available - 1 - retired ≤ (rotor.filter working).length)
    (seen : heard.Sublist (paid.filter working)) : Account where
  available := available
  retired := retired
  budget := (rotor.filter working).take (available - 1 - retired)
  issued := paid.filter working
  heard := heard
  solvent := by omega
  size := by rw [List.length_take, Nat.min_eq_left long]
  order := by
    apply List.prefix_iff_eq_take.mpr
    rw [List.take_take, Nat.min_eq_left (by omega)]
    exact List.prefix_iff_eq_take.mp (legal.filter working)
  matched := seen

def Account.agree (a : Account) : Prop :=
  ∀ j, a.budget.count j = a.heard.count j

def Account.stock (a : Account) := a.available - (a.retired + a.issued.length)
def Account.crossing (a : Account) := a.issued.length - a.heard.length

theorem sideBound (a : Account) (j : Nat) :
    a.heard.count j ≤ a.budget.count j :=
  Nat.le_trans (a.matched.count_le j) (a.order.sublist.count_le j)

theorem discrepancy (a : Account) :
    a.budget.length - a.heard.length = (a.stock - 1) + a.crossing := by
  have := a.solvent
  have := a.matched.length_le
  have := a.size
  unfold Account.stock Account.crossing
  omega

theorem agreement_iff (a : Account) :
    a.agree ↔ a.stock ≤ 1 ∧ a.crossing = 0 := by
  have gap := discrepancy a
  have sub := a.matched.trans a.order.sublist
  have len := sub.length_le
  constructor
  · intro h
    have := (List.perm_iff_count.mpr h).length_eq
    omega
  · intro h
    have eq := sub.eq_of_length (by omega)
    intro j
    rw [eq]

theorem allContacts {V : Type} (atSite : V → Account) :
    (∀ i, (atSite i).agree) ↔
    (∀ i, (atSite i).stock ≤ 1) ∧ (∀ i, (atSite i).crossing = 0) := by
  simp only [agreement_iff, forall_and]

/-- A prefix can continue only by a paid issue or a delivery. Conversely
each outstanding payment or unspent unit still needs an event. -/
theorem finalCut {V : Type} (atSite : V → Account) (more : Prop)
    (remaining : more ↔ ∃ i, 1 < (atSite i).stock ∨ 0 < (atSite i).crossing) :
    (∀ i, (atSite i).agree) ↔ ¬more := by
  rw [allContacts, remaining]
  constructor
  · rintro ⟨hs, hc⟩ ⟨i, hi⟩
    have := hs i
    have := hc i
    omega
  · intro hn
    have aux (i : V) : ¬(1 < (atSite i).stock ∨ 0 < (atSite i).crossing) :=
      fun h => hn ⟨i, h⟩
    constructor <;> intro i <;> specialize aux i <;> omega

/-- Local change of the integer rank on a working issue. Here p and q
are the weights of the payer and recipient, and x,y are the two
successive phases of the payer. The constant c is its positive cost. -/
theorem issueDrop (p q x y c : Nat) (cost : 0 < c)
    (turn : y + q + c = x + p) :
    2 * y + (2 * q + 1) < 2 * (x + p) := by
  omega

theorem arrivalDrop (q added : Nat) (increase : added ≤ q) :
    2 * added < 2 * q + 1 := by
  omega

/-- A visit with r unpaid positions remaining through the named issue pays
the first three, or reaches the issue. Further funding adds positions after it. -/
def waitTurns (r : Nat) := (r - 1) / 3

theorem payThisTurn (r : Nat) (positive : 0 < r) :
    waitTurns r = 0 ↔ r ≤ 3 := by
  unfold waitTurns
  omega

theorem advance (r : Nat) (busy : 3 < r) :
    waitTurns r = waitTurns (r - 3) + 1 := by
  unfold waitTurns
  omega

theorem uniqueWait (f : Nat → Nat)
    (stop : ∀ r, 0 < r → r ≤ 3 → f r = 0)
    (step : ∀ r, 3 < r → f r = f (r - 3) + 1)
    (r : Nat) (positive : 0 < r) : f r = waitTurns r := by
  induction r using Nat.strongRecOn with
  | ind r ih =>
    by_cases h : r ≤ 3
    · exact (stop r positive h).trans ((payThisTurn r positive).mpr h).symm
    · rw [step r (by omega), advance r (by omega), ih (r-3) (by omega) (by omega)]

end OPH.SettlementAccounts
