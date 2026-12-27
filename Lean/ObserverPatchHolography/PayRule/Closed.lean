import ObserverPatchHolography.PayRule.Stop

/-!
# The repair law: a closed screen with a surplus never settles

WHAT IS READ.  The network, the states and the legal payments of
`ObserverPatchHolography.PayRule.Settlement` on a finite set of registers.  A payment is one
step there: no unit is in flight.

WHAT IS ASSUMED.  No gateway of any register leads to a collector (`Network.Closed`), and the
registers hold more units together than there are registers.

WHAT IS PROVED.

* `Network.collected_run_of_closed`, `Network.total_run_of_closed`: on a closed screen no unit
  is collected, and a legal sequence keeps the units that the registers hold together.
* `Network.surplus_of_closed`: with more units than registers, some register holds at least two
  units after every legal sequence, so a further payment is legal.
* `Network.closed_not_complete`: no legal sequence is complete.
* `Network.closed_not_wellFounded`: the relation of legal payments is not well founded, so the
  payments never end.

This is the closed screen of the remark on what the proofs leave.  It lies outside the theorem that
the payments end (`ObserverPatchHolography.PayRule.Stop`), whose hypothesis is a path of gateways
from every register to a collector.

A position in a sequence of payments is a work index.  It is no time of any observer.
-/

namespace OPH.PayRule

open Relation

variable {V : Type*} [DecidableEq V]

omit [DecidableEq V] in
/-- If the registers hold more units together than there are registers, some register holds at
least two units. -/
theorem exists_two_of_card_lt [Fintype V] {t : State V} (ht : Fintype.card V < t.total) :
    ∃ h, 1 < t.stock h := by
  by_contra hno
  have hle1 : ∀ x, t.stock x ≤ 1 := by
    intro x
    by_contra hx
    exact hno ⟨x, by omega⟩
  have hle : t.total ≤ Fintype.card V := by
    have h2 : ∑ x, t.stock x ≤ ∑ _x : V, (1 : ℕ) := Finset.sum_le_sum (fun x _ => hle1 x)
    rw [← Finset.card_eq_sum_ones, Finset.card_univ] at h2
    exact h2
  omega

namespace Network

variable (N : Network V)

/-- No gateway of any register leads to a collector. -/
def Closed : Prop := ∀ h k, N.near h k ≠ none

/-- On a closed screen a payment collects no unit. -/
theorem collected_pay_of_closed (hN : N.Closed) (s : State V) (h : V) :
    (N.pay s h).collected = s.collected := by
  rw [pay_collected, if_neg (hN h (s.hand h)), Nat.add_zero]

/-- On a closed screen a sequence of payments collects no unit. -/
theorem collected_run_of_closed (hN : N.Closed) (s : State V) (l : List V) :
    (N.run s l).collected = s.collected := by
  induction l generalizing s with
  | nil => rfl
  | cons h l ih => rw [run_cons, ih, N.collected_pay_of_closed hN]

/-- On a closed screen a legal sequence keeps the units that the registers hold together. -/
theorem total_run_of_closed [Fintype V] (hN : N.Closed) {s : State V} {l : List V}
    (hl : N.Legal s l) : (N.run s l).total = s.total := by
  have h1 := N.total_run hl
  have h2 := N.collected_run_of_closed hN s l
  omega

/-- **A closed screen with a surplus has a legal payment after every legal sequence.**  If no
gateway leads to a collector and the registers hold more units together than there are registers,
then after every legal sequence some register holds at least two units. -/
theorem surplus_of_closed [Fintype V] (hN : N.Closed) {s : State V}
    (hs : Fintype.card V < s.total) {l : List V} (hl : N.Legal s l) :
    ∃ h, 1 < (N.run s l).stock h := by
  apply exists_two_of_card_lt
  rw [N.total_run_of_closed hN hl]
  exact hs

/-- Under the same hypotheses no legal sequence is complete. -/
theorem closed_not_complete [Fintype V] (hN : N.Closed) {s : State V}
    (hs : Fintype.card V < s.total) (l : List V) : ¬ N.Complete s l := by
  rintro ⟨hl, hset⟩
  obtain ⟨h, hh⟩ := N.surplus_of_closed hN hs hl
  have h1 := hset h
  omega

/-- **The payments never end on a closed screen with a surplus.**  If no gateway leads to a
collector and some state holds more units than there are registers, the relation of legal payments
is not well founded: from that state every chain of legal payments can be continued. -/
theorem closed_not_wellFounded [Fintype V] (hN : N.Closed) {s : State V}
    (hs : Fintype.card V < s.total) : ¬ WellFounded (flip N.Step) := by
  intro hwf
  obtain ⟨t, ht, hmin⟩ := hwf.has_min {t | ReflTransGen N.Step s t} ⟨s, ReflTransGen.refl⟩
  have ht' : ReflTransGen N.Step s t := ht
  obtain ⟨l, hl, rfl⟩ := N.exists_legal_of_reaches ht'
  obtain ⟨h, hh⟩ := N.surplus_of_closed hN hs hl
  have hstep : N.Step (N.run s l) (N.pay (N.run s l) h) := ⟨h, hh, rfl⟩
  have hreach : ReflTransGen N.Step s (N.pay (N.run s l) h) := ht'.tail hstep
  exact hmin (N.pay (N.run s l) h) hreach hstep

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.surplus_of_closed
#print axioms OPH.PayRule.Network.closed_not_complete
#print axioms OPH.PayRule.Network.closed_not_wellFounded
