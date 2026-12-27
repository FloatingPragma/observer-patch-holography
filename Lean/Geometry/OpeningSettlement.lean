import Mathlib.Tactic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.Card

/-!
# An opening settlement certified from signed exits

**What is read.** A reader holds a journal of contacts. The journal names the opening, the
deposits, the debits and the credits that reached the reader, and a credit brings the sender's
journal with it. Beside the journal the reader counts the signed units that left a set of
homes (`exports`) and the distinct ones among them that it received (`seen`).

**What is assumed.** Between the opening and the reading the units change homes only by
payments: a unit moves from one home to another, or it leaves the set and adds one to the
exports. No deposit enters after the opening. This is the hypothesis `History` of
`certified_baseline`. The module does not derive `History` from a journal: `clean_past` shows
that the flag a reader computes on its journal is `false` exactly when no deposit lies in the
past of that journal.

**What follows.** Homes plus exports are conserved along every such history (`cut_balance`).
A reader that received as many distinct signed exits as the opening held units knows that no
unit stayed behind and that it saw every export (`certified_baseline`). When one home holds `2 + credit` units, every
other home holds one unit and the homes hold two units per home in total, the number of homes
is `credit + 1` (`all_two_credits`). A home that keeps
one unit of a positive opening stock has sent, net of receipts, its opening stock minus one
(`net_payments_of_kept_unit`).
-/

set_option autoImplicit false

namespace OPH.OpeningSettlement

/-- The local past of a reading, unfolded as a tree: the opening, a deposit, a debit, or a
credit that joins the sender's past to the receiver's. -/
inductive Journal where
  | opening
  | deposit (earlier : Journal)
  | debit (earlier : Journal)
  | credit (earlier sender : Journal)

/-- The flag a reader computes on its journal: `true` when a deposit lies in its past. -/
def fundingFlag : Journal → Bool
  | .opening => false
  | .deposit _ => true
  | .debit earlier => fundingFlag earlier
  | .credit earlier sender => fundingFlag earlier || fundingFlag sender

/-- The proposition that a deposit lies in the past of a journal. -/
def hasLaterDeposit : Journal → Prop
  | .opening => False
  | .deposit _ => True
  | .debit earlier => hasLaterDeposit earlier
  | .credit earlier sender => hasLaterDeposit earlier ∨ hasLaterDeposit sender

/-- The computed flag is `false` exactly when no deposit lies in the past of the journal. -/
theorem clean_past (j : Journal) : fundingFlag j = false ↔ ¬ hasLaterDeposit j := by
  induction j with simp_all [fundingFlag, hasLaterDeposit]

/-- One payment on a list of units held at homes with `g` units exported: a unit moves from
the payer to the recipient, or it leaves the list and the exports grow by one. -/
inductive Payment {Home : Type*} : List Home → Nat → List Home → Nat → Prop where
  | internal (left right : List Home) (payer recipient : Home) (g : Nat) :
      Payment (left ++ payer :: right) g (left ++ recipient :: right) g
  | export (left right : List Home) (payer : Home) (g : Nat) :
      Payment (left ++ payer :: right) g (left ++ right) (g + 1)

/-- A finite sequence of payments from an opening list with `initial` exports. -/
inductive History {Home : Type*} : List Home → Nat → List Home → Nat → Prop where
  | start (owners : List Home) (g : Nat) : History owners g owners g
  | extend {opening before after : List Home} {g initial final : Nat} :
      History opening initial before g → Payment before g after final →
      History opening initial after final

/-- One payment conserves the number of held units plus the number of exports. -/
theorem payment_balance {Home : Type*} {before after : List Home} {g final : Nat}
    (p : Payment before g after final) :
    before.length + g = after.length + final := by
  rcases p with ⟨left, right, payer, recipient, g⟩ | ⟨left, right, payer, g⟩
  · simp only [List.length_append, List.length_cons]
  · simp only [List.length_append, List.length_cons]
    omega

/-- A history of payments conserves the number of held units plus the number of exports. -/
theorem cut_balance {Home : Type*} {opening after : List Home} {initial final : Nat}
    (h : History opening initial after final) :
    opening.length + initial = after.length + final := by
  induction h with
  | start => rfl
  | extend _ p ih => exact ih.trans (payment_balance p)

/-- If a history starts with no export, and the reader received `seen` distinct signed exports
with `seen` equal to the number of opening units, then no unit stayed behind and the reader
saw every export. -/
theorem certified_baseline {Home : Type*} {opening remaining : List Home} {exports seen : Nat}
    (h : History opening 0 remaining exports) (distinctGroundDebits : seen ≤ exports)
    (measured : seen = opening.length) : remaining = [] ∧ seen = exports := by
  have balance := cut_balance h
  have empty : remaining.length = 0 := by omega
  exact ⟨List.length_eq_zero_iff.mp empty, by omega⟩

section Collector

open scoped BigOperators
open Finset

/-- On a finite set of homes with two units per home in total, one unit at every home other
than the collector and `2 + credit` units at the collector, the number of homes is
`credit + 1`. -/
theorem all_two_credits {V : Type} [Fintype V] [DecidableEq V]
    (sink : V) (final : V → ℕ) (credit : ℕ)
    (cashier : final sink = 2 + credit)
    (retained : ∀ v, v ≠ sink → final v = 1)
    (balance : ∑ v, final v = 2 * Fintype.card V) :
    credit + 1 = Fintype.card V := by
  classical
  have piece : ∑ v ∈ (univ.erase sink), final v = (univ.erase sink).card := by
    calc
      _ = ∑ _v ∈ (univ.erase sink), (1 : ℕ) := by
        apply sum_congr rfl
        intro v hv
        exact retained v (mem_erase.mp hv).1
      _ = _ := by simp
  have parts := sum_erase_add (s := (univ : Finset V)) (f := final) (mem_univ sink)
  rw [piece, cashier, balance] at parts
  have sizes := card_erase_add_one (s := (univ : Finset V)) (a := sink) (mem_univ sink)
  rw [card_univ] at sizes
  omega

end Collector

/-- A home with opening stock `opening ≥ 0`, a stock `current` between zero and one at the
reading, the ledger `current + sent = opening + received`, and one unit kept whenever the
opening stock is positive, has `max 0 (sent - received) = max 0 (opening - 1)`. -/
theorem net_payments_of_kept_unit (opening current sent received : ℤ)
    (h₀ : 0 ≤ opening) (hc : 0 ≤ current) (guardOff : current ≤ 1)
    (ledger : current + sent = opening + received)
    (keepsOne : 0 < opening → 1 ≤ current) :
    max 0 (sent - received) = max 0 (opening - 1) := by
  by_cases hp : 0 < opening
  · have := keepsOne hp
    congr 1
    omega
  · have a : sent - received ≤ 0 := by omega
    have b : opening - 1 ≤ 0 := by omega
    rw [max_eq_left a, max_eq_left b]

#print axioms clean_past
#print axioms cut_balance
#print axioms certified_baseline
#print axioms all_two_credits
#print axioms net_payments_of_kept_unit

end OPH.OpeningSettlement
