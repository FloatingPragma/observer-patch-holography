import Mathlib.Logic.Relation
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.List.Perm.Basic
import Mathlib.Data.List.Count
import Mathlib.Tactic.SplitIfs
import Mathlib.Tactic.Push

/-!
# The repair law: legal payments and one final state

WHAT IS READ.  A set of registers.  Each register holds a stock of units and a hand that shows one
of its three gateways.  A gateway leads to a register or to a collector (`Network.near`, with
`none` for a collector).  A state (`State`) holds the stocks, the hands, the number of payments
made through every gateway and the number of units collected.

THE RULE.  A register that holds more than one unit pays one unit through the gateway its hand
shows, and the hand moves to the next gateway in the cyclic order `0, 1, 2` (`Network.pay`,
`Network.Step`).  A sequence of payments is legal when every payer holds more than one unit at its
moment (`Network.Legal`), and complete when no register holds more than one unit at its end
(`Network.Complete`).

WHAT IS PROVED.

* `Network.pay_comm`, `Network.diamond`: two different registers that can pay leave each other
  able to pay, and both orders give the same state.
* `Network.confluent`: two legal sequences from one state extend to a common state.
* `Network.complete_run_eq`: all complete sequences from one state end in the same state: the same
  stocks, hands, payments through every gateway and units collected.
* `Network.complete_count_eq`, `Network.complete_perm`, `Network.complete_length_eq`: all complete
  sequences give every register the same number of payments, so each is a rearrangement of every
  other.
* `Network.legal_extends_to_complete`, `Network.legal_count_le`: if one complete sequence exists,
  every legal sequence extends to a complete one, and no register pays more often in a legal
  sequence than in a complete one.
* `Network.stock_eq_one_of_complete`: at the end of a complete sequence a register that opened
  with at least one unit holds exactly one.
* `Network.work_final`, `Network.work_final_eq`, `Network.work_payers_perm`: when grants of units
  arrive in the course of the work, the final state is the final state of the opening with every
  grant added at the start, and two works that grant every register the same total end in the
  same state with the same number of payments at every register.

WHAT IS ASSUMED.  Nothing about the network: the statements hold for every assignment of gateways,
with or without a path to a collector.  The statements about complete sequences are empty for a
state that admits none.  `ObserverPatchHolography.PayRule.Stop` proves that complete sequences
exist when every register has a path of gateways to a collector.

ATOMIC PAYMENTS.  In this module a payment is one step: the unit reaches the receiver or the
collector at the payment, and no unit is in flight.  `ObserverPatchHolography.PayRule.Lanes`
splits a payment into its issue and its receipt, and `ObserverPatchHolography.PayRule.Service`
counts the units that wait for delivery and shows that every half-service is a legal sequence of
these atomic payments.  A grant enters a state when it is deposited (`Network.act`); a grant that
the work makes later is no part of an earlier stock.

A position in a sequence of payments is a work index.  It is no time of any observer.  A collector
is a counter: it keeps units and holds no hand, no journal and no clock.
-/

namespace OPH.PayRule

open Relation

variable {V : Type*} [DecidableEq V]

/-- A network of registers.  Gateway `k` of register `h` leads to the register `near h k`, or to
a collector when `near h k = none`. -/
structure Network (V : Type*) where
  /-- The register behind gateway `k` of register `h`; `none` for a collector. -/
  near : V → Fin 3 → Option V

/-- What the registers hold at one moment of the work. -/
@[ext]
structure State (V : Type*) where
  /-- The number of units that each register holds. -/
  stock : V → ℕ
  /-- The gateway that the hand of each register shows. -/
  hand : V → Fin 3
  /-- The number of payments made through each gateway of each register. -/
  sent : V → Fin 3 → ℕ
  /-- The number of units that the collectors keep. -/
  collected : ℕ

/-- No register holds more than one unit, so no legal payment is left. -/
def State.Settled (s : State V) : Prop := ∀ h, s.stock h ≤ 1

/-- The number of payments that register `h` has made through its three gateways together. -/
def State.paid (s : State V) (h : V) : ℕ := ∑ k, s.sent h k

/-- The state with `g x` further units at every register `x`. -/
def State.addStock (s : State V) (g : V → ℕ) : State V :=
  { s with stock := fun x => s.stock x + g x }

namespace Network

variable (N : Network V)

/-! ## One payment -/

/-- The state after register `h` pays one unit through the gateway its hand shows.  The unit
reaches the register behind the gateway or a collector, the count of the gateway rises by one and
the hand moves to the next gateway. -/
def pay (s : State V) (h : V) : State V where
  stock x := (if x = h then s.stock x - 1 else s.stock x)
    + (if N.near h (s.hand h) = some x then 1 else 0)
  hand x := if x = h then s.hand h + 1 else s.hand x
  sent x k := s.sent x k + (if x = h then (if k = s.hand h then 1 else 0) else 0)
  collected := s.collected + (if N.near h (s.hand h) = none then 1 else 0)

/-- The stocks after one payment of `h`. -/
theorem pay_stock (s : State V) (h x : V) :
    (N.pay s h).stock x = (if x = h then s.stock x - 1 else s.stock x)
      + (if N.near h (s.hand h) = some x then 1 else 0) := rfl

/-- The hands after one payment of `h`. -/
theorem pay_hand (s : State V) (h x : V) :
    (N.pay s h).hand x = if x = h then s.hand h + 1 else s.hand x := rfl

/-- The counts of the gateways after one payment of `h`. -/
theorem pay_sent (s : State V) (h x : V) (k : Fin 3) :
    (N.pay s h).sent x k
      = s.sent x k + (if x = h then (if k = s.hand h then 1 else 0) else 0) := rfl

/-- The units collected after one payment of `h`. -/
theorem pay_collected (s : State V) (h : V) :
    (N.pay s h).collected
      = s.collected + (if N.near h (s.hand h) = none then 1 else 0) := rfl

/-- A payment leaves the hand of every other register where it stands. -/
theorem pay_hand_of_ne (s : State V) {h x : V} (hx : x ≠ h) :
    (N.pay s h).hand x = s.hand x := by
  rw [pay_hand, if_neg hx]

/-- A payment takes no unit from another register. -/
theorem stock_le_pay_of_ne (s : State V) {h x : V} (hx : x ≠ h) :
    s.stock x ≤ (N.pay s h).stock x := by
  rw [pay_stock, if_neg hx]
  exact Nat.le_add_right _ _

/-- A payment by a register that holds more than one unit leaves every register that held a unit
with at least one. -/
theorem one_le_stock_pay {s : State V} {h x : V} (hh : 1 < s.stock h) (hx : 1 ≤ s.stock x) :
    1 ≤ (N.pay s h).stock x := by
  rw [pay_stock]
  by_cases e : x = h
  · have hx' : 1 < s.stock x := by rw [e]; exact hh
    rw [if_pos e]
    omega
  · rw [if_neg e]
    omega

/-- A payment raises the payment count of the payer by one and of no other register. -/
theorem paid_pay (s : State V) (h x : V) :
    (N.pay s h).paid x = s.paid x + if x = h then 1 else 0 := by
  by_cases e : x = h
  · simp [State.paid, pay_sent, e, Finset.sum_add_distrib]
  · simp [State.paid, pay_sent, e]

/-- **Two payers do not disturb each other.**  When two different registers hold more than one
unit each, both orders of their payments give the same state. -/
theorem pay_comm (s : State V) {h g : V} (hne : h ≠ g) (hh : 1 < s.stock h)
    (hg : 1 < s.stock g) : N.pay (N.pay s h) g = N.pay (N.pay s g) h := by
  refine State.ext ?_ ?_ ?_ ?_
  · funext x
    simp only [pay_stock, pay_hand, if_neg hne, if_neg (Ne.symm hne)]
    by_cases a : x = h
    · have b : ¬ x = g := fun b => hne (a.symm.trans b)
      have hx : 1 < s.stock x := by rw [a]; exact hh
      simp only [if_pos a, if_neg b]
      omega
    · by_cases b : x = g
      · have hx : 1 < s.stock x := by rw [b]; exact hg
        simp only [if_neg a, if_pos b]
        omega
      · simp only [if_neg a, if_neg b]
        omega
  · funext x
    simp only [pay_hand, if_neg hne, if_neg (Ne.symm hne)]
    by_cases a : x = h
    · have b : ¬ x = g := fun b => hne (a.symm.trans b)
      simp only [if_pos a, if_neg b]
    · by_cases b : x = g
      · simp only [if_neg a, if_pos b]
      · simp only [if_neg a, if_neg b]
  · funext x k
    simp only [pay_sent, pay_hand, if_neg hne, if_neg (Ne.symm hne)]
    exact Nat.add_right_comm _ _ _
  · simp only [pay_collected, pay_hand, if_neg hne, if_neg (Ne.symm hne)]
    exact Nat.add_right_comm _ _ _

/-- A payment is legal when the payer holds more than one unit.  `Step s t` says that one legal
payment leads from `s` to `t`. -/
def Step (s t : State V) : Prop := ∃ h, 1 < s.stock h ∧ t = N.pay s h

/-- No legal payment is left exactly when no register holds more than one unit. -/
theorem not_step_iff_settled (s : State V) : (∀ t, ¬ N.Step s t) ↔ s.Settled := by
  constructor
  · intro hs h
    by_contra hh
    exact hs (N.pay s h) ⟨h, by omega, rfl⟩
  · rintro hs t ⟨h, hh, -⟩
    have := hs h
    omega

/-- **The diamond.**  Two legal payments from one state are the same payment, or each leaves the
other legal and the two orders meet in one state. -/
theorem diamond {s y z : State V} (hy : N.Step s y) (hz : N.Step s z) :
    y = z ∨ ∃ w, N.Step y w ∧ N.Step z w := by
  obtain ⟨h, hh, rfl⟩ := hy
  obtain ⟨g, hg, rfl⟩ := hz
  by_cases e : h = g
  · subst e
    exact Or.inl rfl
  · refine Or.inr ⟨N.pay (N.pay s h) g, ⟨g, ?_, rfl⟩, ⟨h, ?_, N.pay_comm s e hh hg⟩⟩
    · exact lt_of_lt_of_le hg (N.stock_le_pay_of_ne s (Ne.symm e))
    · exact lt_of_lt_of_le hh (N.stock_le_pay_of_ne s e)

/-- **Confluence.**  Two sequences of legal payments from one state extend to a common state.  No
hypothesis on the network enters. -/
theorem confluent {s y z : State V} (hy : ReflTransGen N.Step s y)
    (hz : ReflTransGen N.Step s z) :
    ∃ w, ReflTransGen N.Step y w ∧ ReflTransGen N.Step z w :=
  Relation.church_rosser (fun a b c hab hac => by
    rcases N.diamond hab hac with e | ⟨w, hbw, hcw⟩
    · exact ⟨b, ReflGen.refl, e ▸ ReflTransGen.refl⟩
    · exact ⟨w, ReflGen.single hbw, ReflTransGen.single hcw⟩) hy hz

/-- A settled state is the end of every sequence of legal payments that starts at it. -/
theorem eq_of_settled_reaches {y w : State V} (hy : y.Settled)
    (h : ReflTransGen N.Step y w) : y = w := by
  rcases h.cases_head with e | ⟨c, hc, -⟩
  · exact e
  · exact absurd hc ((N.not_step_iff_settled y).mpr hy c)

/-- **One final state.**  Two settled states that legal payments reach from one state are
equal. -/
theorem final_unique {s y z : State V} (hy : ReflTransGen N.Step s y) (hys : y.Settled)
    (hz : ReflTransGen N.Step s z) (hzs : z.Settled) : y = z := by
  obtain ⟨w, hyw, hzw⟩ := N.confluent hy hz
  rw [N.eq_of_settled_reaches hys hyw, N.eq_of_settled_reaches hzs hzw]

/-! ## Sequences of payments -/

/-- The state after the registers of the list `l` pay, one after another. -/
def run (s : State V) (l : List V) : State V := l.foldl N.pay s

@[simp] theorem run_nil (s : State V) : N.run s [] = s := rfl

@[simp] theorem run_cons (s : State V) (h : V) (l : List V) :
    N.run s (h :: l) = N.run (N.pay s h) l := rfl

/-- Two sequences of payments one after the other form one sequence. -/
theorem run_append (s : State V) (l₁ l₂ : List V) :
    N.run s (l₁ ++ l₂) = N.run (N.run s l₁) l₂ := List.foldl_append

/-- The sequence of payments `l` is legal from `s`: every payer holds more than one unit at the
moment of its payment. -/
def Legal : State V → List V → Prop
  | _, [] => True
  | s, h :: l => 1 < s.stock h ∧ Legal (N.pay s h) l

/-- A legal sequence that cannot be continued: at its end no register holds more than one
unit. -/
def Complete (s : State V) (l : List V) : Prop := N.Legal s l ∧ (N.run s l).Settled

/-- Two sequences one after the other are legal exactly when the first is legal and the second is
legal from the state the first leaves. -/
theorem legal_append {s : State V} {l₁ l₂ : List V} :
    N.Legal s (l₁ ++ l₂) ↔ N.Legal s l₁ ∧ N.Legal (N.run s l₁) l₂ := by
  induction l₁ generalizing s with
  | nil => exact ⟨fun h => ⟨trivial, h⟩, fun h => h.2⟩
  | cons h l ih =>
    show (1 < s.stock h ∧ N.Legal (N.pay s h) (l ++ l₂))
      ↔ (1 < s.stock h ∧ N.Legal (N.pay s h) l) ∧ N.Legal (N.run (N.pay s h) l) l₂
    rw [ih, and_assoc]

/-- A legal sequence is a chain of legal payments. -/
theorem legal_reaches {s : State V} {l : List V} (hl : N.Legal s l) :
    ReflTransGen N.Step s (N.run s l) := by
  induction l generalizing s with
  | nil => exact ReflTransGen.refl
  | cons h l ih => exact ReflTransGen.head ⟨h, hl.1, rfl⟩ (ih hl.2)

/-- A chain of legal payments is the run of a legal sequence. -/
theorem exists_legal_of_reaches {s t : State V} (h : ReflTransGen N.Step s t) :
    ∃ l, N.Legal s l ∧ N.run s l = t := by
  induction h using ReflTransGen.head_induction_on with
  | refl => exact ⟨[], trivial, rfl⟩
  | head hab _ ih =>
    obtain ⟨g, hg, rfl⟩ := hab
    obtain ⟨l, hl, hrun⟩ := ih
    exact ⟨g :: l, ⟨hg, hl⟩, hrun⟩

/-- The payment count of a register after a sequence is its count before plus the number of its
payments in the sequence. -/
theorem paid_run (s : State V) (l : List V) (x : V) :
    (N.run s l).paid x = s.paid x + l.count x := by
  induction l generalizing s with
  | nil => simp
  | cons h l ih =>
    rw [run_cons, ih, paid_pay]
    by_cases e : x = h
    · subst e
      rw [if_pos rfl, List.count_cons_self]
      omega
    · rw [if_neg e, List.count_cons_of_ne (Ne.symm e)]
      omega

/-- Legal payments leave every register that held a unit with at least one. -/
theorem one_le_stock_run {s : State V} {l : List V} (hl : N.Legal s l) {x : V}
    (hx : 1 ≤ s.stock x) : 1 ≤ (N.run s l).stock x := by
  induction l generalizing s with
  | nil => exact hx
  | cons h l ih => exact ih hl.2 (N.one_le_stock_pay hl.1 hx)

/-! ## The same counts for every order of work -/

/-- **One final state for every order of work.**  All complete sequences from one state end in
the same state: the same stocks, the same hands, the same number of payments through every gateway
and the same number of units collected. -/
theorem complete_run_eq {s : State V} {l₁ l₂ : List V} (h₁ : N.Complete s l₁)
    (h₂ : N.Complete s l₂) : N.run s l₁ = N.run s l₂ :=
  N.final_unique (N.legal_reaches h₁.1) h₁.2 (N.legal_reaches h₂.1) h₂.2

/-- **The same number of payments for every register.**  Two complete sequences from one state
hold every register equally often. -/
theorem complete_count_eq {s : State V} {l₁ l₂ : List V} (h₁ : N.Complete s l₁)
    (h₂ : N.Complete s l₂) (x : V) : l₁.count x = l₂.count x := by
  have h := congrArg (fun t : State V => t.paid x) (N.complete_run_eq h₁ h₂)
  simp only [paid_run] at h
  omega

/-- Two complete sequences from one state are rearrangements of each other. -/
theorem complete_perm {s : State V} {l₁ l₂ : List V} (h₁ : N.Complete s l₁)
    (h₂ : N.Complete s l₂) : l₁.Perm l₂ :=
  List.perm_iff_count.mpr (N.complete_count_eq h₁ h₂)

/-- Two complete sequences from one state have the same length. -/
theorem complete_length_eq {s : State V} {l₁ l₂ : List V} (h₁ : N.Complete s l₁)
    (h₂ : N.Complete s l₂) : l₁.length = l₂.length :=
  (N.complete_perm h₁ h₂).length_eq

/-- If one complete sequence exists, every legal sequence extends to a complete sequence, and the
extension ends in the same state. -/
theorem legal_extends_to_complete {s : State V} {l c : List V} (hl : N.Legal s l)
    (hc : N.Complete s c) :
    ∃ l', N.Complete s (l ++ l') ∧ N.run s (l ++ l') = N.run s c := by
  obtain ⟨w, hw₁, hw₂⟩ := N.confluent (N.legal_reaches hl) (N.legal_reaches hc.1)
  have e := N.eq_of_settled_reaches hc.2 hw₂
  obtain ⟨l', hl', hrun⟩ := N.exists_legal_of_reaches hw₁
  have hfin : N.run s (l ++ l') = N.run s c := by rw [run_append, hrun, e]
  exact ⟨l', ⟨N.legal_append.mpr ⟨hl, hl'⟩, hfin ▸ hc.2⟩, hfin⟩

/-- **No register pays more often than in a complete sequence.**  In every legal sequence each
register pays at most as often as in a complete sequence from the same state. -/
theorem legal_count_le {s : State V} {l c : List V} (hl : N.Legal s l) (hc : N.Complete s c)
    (x : V) : l.count x ≤ c.count x := by
  obtain ⟨l', hl', -⟩ := N.legal_extends_to_complete hl hc
  have h := N.complete_count_eq hl' hc x
  rw [List.count_append] at h
  omega

/-- A legal sequence is at most as long as a complete sequence from the same state. -/
theorem legal_length_le {s : State V} {l c : List V} (hl : N.Legal s l) (hc : N.Complete s c) :
    l.length ≤ c.length := by
  obtain ⟨l', hl', -⟩ := N.legal_extends_to_complete hl hc
  have h := N.complete_length_eq hl' hc
  rw [List.length_append] at h
  omega

/-- At the end of a complete sequence every register that opened with at least one unit holds
exactly one. -/
theorem stock_eq_one_of_complete {s : State V} {l : List V} (hl : N.Complete s l) {x : V}
    (hx : 1 ≤ s.stock x) : (N.run s l).stock x = 1 :=
  le_antisymm (hl.2 x) (N.one_le_stock_run hl.1 hx)

/-! ## Grants in the course of the work -/

/-- A payment commutes with added stock when the payer holds a unit of its own. -/
theorem pay_addStock (s : State V) (g : V → ℕ) {h : V} (hh : 1 ≤ s.stock h) :
    N.pay (s.addStock g) h = (N.pay s h).addStock g := by
  refine State.ext ?_ rfl rfl rfl
  funext x
  show (if x = h then s.stock x + g x - 1 else s.stock x + g x)
        + (if N.near h (s.hand h) = some x then 1 else 0)
      = (if x = h then s.stock x - 1 else s.stock x)
        + (if N.near h (s.hand h) = some x then 1 else 0) + g x
  by_cases e : x = h
  · have hx : 1 ≤ s.stock x := by rw [e]; exact hh
    rw [if_pos e, if_pos e]
    omega
  · rw [if_neg e, if_neg e]
    omega

/-- A legal sequence stays legal when stock is added at the start, and it ends in the same state
with the added stock on top. -/
theorem legal_addStock {s : State V} {l : List V} (hl : N.Legal s l) (g : V → ℕ) :
    N.Legal (s.addStock g) l ∧ N.run (s.addStock g) l = (N.run s l).addStock g := by
  induction l generalizing s with
  | nil => exact ⟨trivial, rfl⟩
  | cons h l ih =>
    have e := N.pay_addStock s g (Nat.le_of_lt hl.1)
    obtain ⟨h1, h2⟩ := ih hl.2
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · show 1 < s.stock h + g h
      have := hl.1
      omega
    · rw [e]
      exact h1
    · rw [run_cons, e, h2, run_cons]

/-- One piece of work with grants: a payment by a register, or a grant of `n` units to a
register. -/
inductive Action (V : Type*)
  | pay (h : V)
  | grant (x : V) (n : ℕ)

/-- The state after one piece of work. -/
def act (s : State V) : Action V → State V
  | .pay h => N.pay s h
  | .grant x n => s.addStock (fun y => if y = x then n else 0)

/-- The state after the work `w`: payments and grants in the order of the list. -/
def work (s : State V) (w : List (Action V)) : State V := w.foldl N.act s

/-- Every payment of the work `w` is legal at its moment, with the grants that precede it. -/
def LegalWork : State V → List (Action V) → Prop
  | _, [] => True
  | s, .pay h :: w => 1 < s.stock h ∧ LegalWork (N.pay s h) w
  | s, .grant x n :: w => LegalWork (s.addStock (fun y => if y = x then n else 0)) w

/-- The units that the work `w` grants to each register. -/
def granted : List (Action V) → V → ℕ
  | [] => fun _ => 0
  | .pay _ :: w => granted w
  | .grant x n :: w => fun y => (if y = x then n else 0) + granted w y

/-- The payers of the work `w` in their order. -/
def payers : List (Action V) → List V
  | [] => []
  | .pay h :: w => h :: payers w
  | .grant _ _ :: w => payers w

/-- **Grants can be moved to the start.**  The payments of a legal work with grants form a legal
sequence from the opening with every grant added at the start, and both end in the same state. -/
theorem work_eq_run_granted {s : State V} {w : List (Action V)} (hw : N.LegalWork s w) :
    N.Legal (s.addStock (granted w)) (payers w)
      ∧ N.run (s.addStock (granted w)) (payers w) = N.work s w := by
  induction w generalizing s with
  | nil =>
    refine ⟨trivial, ?_⟩
    show s.addStock (fun _ => 0) = s
    exact State.ext rfl rfl rfl rfl
  | cons a w ih =>
    cases a with
    | pay h =>
      obtain ⟨hh, hw'⟩ := hw
      obtain ⟨h1, h2⟩ := ih hw'
      have e : N.pay (s.addStock (granted w)) h = (N.pay s h).addStock (granted w) :=
        N.pay_addStock s _ (Nat.le_of_lt hh)
      refine ⟨⟨?_, ?_⟩, ?_⟩
      · show 1 < s.stock h + granted w h
        omega
      · show N.Legal (N.pay (s.addStock (granted w)) h) (payers w)
        rw [e]
        exact h1
      · show N.run (N.pay (s.addStock (granted w)) h) (payers w) = N.work (N.pay s h) w
        rw [e]
        exact h2
    | grant x n =>
      obtain ⟨h1, h2⟩ := ih hw
      have e : s.addStock (granted (Action.grant x n :: w))
          = (s.addStock (fun y => if y = x then n else 0)).addStock (granted w) := by
        refine State.ext ?_ rfl rfl rfl
        funext y
        show s.stock y + ((if y = x then n else 0) + granted w y)
          = s.stock y + (if y = x then n else 0) + granted w y
        omega
      refine ⟨?_, ?_⟩
      · show N.Legal (s.addStock (granted (Action.grant x n :: w))) (payers w)
        rw [e]
        exact h1
      · show N.run (s.addStock (granted (Action.grant x n :: w))) (payers w)
          = N.work (s.addStock (fun y => if y = x then n else 0)) w
        rw [e]
        exact h2

/-- The payments of a legal work with grants that ends with no register above one unit form a
complete sequence from the opening with every grant added at the start. -/
theorem work_complete {s : State V} {w : List (Action V)} (hw : N.LegalWork s w)
    (hend : (N.work s w).Settled) : N.Complete (s.addStock (granted w)) (payers w) := by
  obtain ⟨h1, h2⟩ := N.work_eq_run_granted hw
  exact ⟨h1, by rw [h2]; exact hend⟩

/-- **Grants in the course of the work change no final count.**  If a legal work with grants ends
with no register above one unit, its final state is the final state of every complete sequence
from the opening with every grant added at the start. -/
theorem work_final {s : State V} {w : List (Action V)} (hw : N.LegalWork s w)
    (hend : (N.work s w).Settled) {l : List V} (hl : N.Complete (s.addStock (granted w)) l) :
    N.work s w = N.run (s.addStock (granted w)) l := by
  rw [← (N.work_eq_run_granted hw).2]
  exact N.complete_run_eq (N.work_complete hw hend) hl

/-- **The same final state for every order of work with grants.**  Two legal works from one
state that grant every register the same total and end with no register above one unit end in the
same state: the same stocks, hands, payments through every gateway and units collected. -/
theorem work_final_eq {s : State V} {w₁ w₂ : List (Action V)} (h₁ : N.LegalWork s w₁)
    (h₂ : N.LegalWork s w₂) (hg : granted w₁ = granted w₂) (e₁ : (N.work s w₁).Settled)
    (e₂ : (N.work s w₂).Settled) : N.work s w₁ = N.work s w₂ := by
  have c₁ := N.work_complete h₁ e₁
  have c₂ := N.work_complete h₂ e₂
  rw [hg] at c₁
  rw [← (N.work_eq_run_granted h₁).2, ← (N.work_eq_run_granted h₂).2, hg]
  exact N.complete_run_eq c₁ c₂

/-- Two legal works from one state that grant every register the same total and end with no
register above one unit hold the same payments: every register pays equally often in both. -/
theorem work_payers_perm {s : State V} {w₁ w₂ : List (Action V)} (h₁ : N.LegalWork s w₁)
    (h₂ : N.LegalWork s w₂) (hg : granted w₁ = granted w₂) (e₁ : (N.work s w₁).Settled)
    (e₂ : (N.work s w₂).Settled) : (payers w₁).Perm (payers w₂) := by
  have c₁ := N.work_complete h₁ e₁
  rw [hg] at c₁
  exact N.complete_perm c₁ (N.work_complete h₂ e₂)

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.pay_comm
#print axioms OPH.PayRule.Network.diamond
#print axioms OPH.PayRule.Network.confluent
#print axioms OPH.PayRule.Network.complete_run_eq
#print axioms OPH.PayRule.Network.complete_count_eq
#print axioms OPH.PayRule.Network.complete_perm
#print axioms OPH.PayRule.Network.legal_extends_to_complete
#print axioms OPH.PayRule.Network.legal_count_le
#print axioms OPH.PayRule.Network.stock_eq_one_of_complete
#print axioms OPH.PayRule.Network.work_final
#print axioms OPH.PayRule.Network.work_final_eq
#print axioms OPH.PayRule.Network.work_payers_perm
