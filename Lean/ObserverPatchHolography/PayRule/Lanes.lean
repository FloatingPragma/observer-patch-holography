import ObserverPatchHolography.PayRule.Stop

/-!
# The repair law: one history under the lane rule

WHAT IS READ.  Every register keeps a stock, a hand, the number of its payments through each
side, its credit count, its records (`Reg.book`, of any type) and its journal (`Reg.journal`, a
list of lines).  A debit line names the side, the ordinal of the payment on that side, counted
from one, and the payload.  A credit line names the paying register, its side, the same ordinal
and the same payload, so the two lines of one payment name one contact.  A rule of records
(`Records`) gives the payload of a payment, the payer's records after a debit and the receiver's
records after a credit.  The labels, pages, seals, offers and acknowledgements of the law form
one such rule, and every statement here holds for every rule of records.  A unit that is issued
and not received waits in the slot of its payer's side (`Bank.mail`).

THE LANE RULE.  A half-service has two parts.  In the issue every sender makes `min 3 (s - 1)`
payments from its stock `s`, one after another, each through the side its hand shows; a unit to
a collector is kept by the collector (`Network.payBank`, `Network.issue`).  In the receipt every
receiver takes the units that wait for it in the order of its priority list of incoming gateways
(`Network.receive`).  Independent work means: the senders issue one after another in the order
of one list, and then the receivers take their arrivals one after another in the order of a
second list (`Network.half`).  A sender reads and writes only its own register and the slots of
its own sides, and adds to the count of the collectors.  A receiver reads and writes only its
own register and the slots that lead to it.

WHAT IS PROVED.
* `Network.issue_comm`, `Network.receive_comm`: two different senders give the same bank in both
  orders, and so do two different receivers.
* `Network.half_perm`: the bank after a half-service is the same for every order of the senders
  and every order of the receivers: the same stocks, hands, counts, records and journals at every
  register, the same units in flight and the same units collected.
* `Network.history_eq`: in a service whose lanes alternate, with a preparation that acts before
  every half-service, every schedule that lists each register of the issuing lane once as a
  sender and each register of the other lane once as a receiver gives the same bank after every
  half-service.
* `Network.journal_prefix_history`: the journal of every register after a half-service begins
  with its journal before, so no line is revised.  `Network.book_le_history`: when the rule of
  records only extends records, the records of a register only grow.
* `Records.payReg_hand`, `Records.payReg_credits`, `Records.creditOwn_hand`,
  `Records.creditOwn_credits`, `Network.payReg_counts`: a debit turns the hand and leaves the
  credit count, a credit raises the credit count and leaves the hand, and the payments of a visit
  depend on the stock, the hand and the counts of the payer and on nothing else.

WHAT IS ASSUMED.  The priority lists, the rule of records and the preparation are fixed and the
same in the compared runs.  No property of the network enters: the issue precedes the receipt in
every half-service, and the lanes enter through the schedule.

A half-service and a position in a list of work are work indices.  They are no time of any
observer.
-/

namespace OPH.PayRule

/-- One line of a journal. -/
inductive Line (V P : Type*) where
  /-- The `n`-th payment of the register through its side `k`, with the payload `p`. -/
  | debit (k : Fin 3) (n : ℕ) (p : P)
  /-- The receipt of the `n`-th payment of register `u` through its side `k`, with the payload
  `p`. -/
  | credit (u : V) (k : Fin 3) (n : ℕ) (p : P)

/-- What one register holds under the lane rule. -/
structure Reg (V B P : Type*) where
  /-- The units that the register holds. -/
  stock : ℕ
  /-- The side that its hand shows. -/
  hand : Fin 3
  /-- The number of its payments through each side. -/
  sent : Fin 3 → ℕ
  /-- The number of its credits. -/
  credits : ℕ
  /-- Its records. -/
  book : B
  /-- Its journal. -/
  journal : List (Line V P)

/-- A rule of records: what travels with a unit, and how payer and receiver change their records.
-/
structure Records (V B P : Type*) where
  /-- The payload of a payment of register `h` through side `k`, read from the payer's register
  before the payment. -/
  carry : V → Fin 3 → Reg V B P → P
  /-- The records of register `h` after its debit through side `k`, read from its register
  before the debit. -/
  onDebit : V → Fin 3 → Reg V B P → B
  /-- The records of receiver `v` after the credit of the payment of `u` through side `k` with
  the payload `p`, read from the receiver's register before the credit. -/
  onCredit : V → V → Fin 3 → P → Reg V B P → B

/-- The bank of the computation: every register, the unit in flight in the slot of every register
and side, and the units that the collectors keep.  No observer holds the bank. -/
@[ext]
structure Bank (V B P : Type*) where
  /-- The registers. -/
  regs : V → Reg V B P
  /-- The unit in flight from side `k` of register `u`: ordinal and payload. -/
  mail : V → Fin 3 → Option (ℕ × P)
  /-- The units that the collectors keep. -/
  collected : ℕ

/-- The number of payments of a visit from the stock `s`: `min 3 (s - 1)`, so none for `s ≤ 1`.
-/
def visits (s : ℕ) : ℕ := min 3 (s - 1)

variable {V B P : Type*} [DecidableEq V]

/-- One credit of receiver `v` for the arrival `a = (u, k, n, p)`: the stock and the credit count
rise by one, the records change by the rule, and the credit line is appended. -/
def Records.creditOwn (Q : Records V B P) (v : V) (r : Reg V B P) (a : V × Fin 3 × ℕ × P) :
    Reg V B P where
  stock := r.stock + 1
  hand := r.hand
  sent := r.sent
  credits := r.credits + 1
  book := Q.onCredit v a.1 a.2.1 a.2.2.2 r
  journal := r.journal ++ [Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2]

/-- The register of sender `h` after one payment: the stock falls by one, the count of the side
of the hand rises by one, the hand moves to the next side, the records change by the rule and the
debit line is appended. -/
def Records.payReg (Q : Records V B P) (h : V) (r : Reg V B P) : Reg V B P where
  stock := r.stock - 1
  hand := r.hand + 1
  sent := Function.update r.sent r.hand (r.sent r.hand + 1)
  credits := r.credits
  book := Q.onDebit h r.hand r
  journal := r.journal ++ [Line.debit r.hand (r.sent r.hand + 1) (Q.carry h r.hand r)]

omit [DecidableEq V] in
/-- A debit moves the hand to the next side. -/
theorem Records.payReg_hand (Q : Records V B P) (h : V) (r : Reg V B P) :
    (Q.payReg h r).hand = r.hand + 1 := rfl

omit [DecidableEq V] in
/-- A debit leaves the credit count where it stands. -/
theorem Records.payReg_credits (Q : Records V B P) (h : V) (r : Reg V B P) :
    (Q.payReg h r).credits = r.credits := rfl

omit [DecidableEq V] in
/-- A credit leaves the hand where it stands. -/
theorem Records.creditOwn_hand (Q : Records V B P) (v : V) (r : Reg V B P)
    (a : V × Fin 3 × ℕ × P) : (Q.creditOwn v r a).hand = r.hand := rfl

omit [DecidableEq V] in
/-- A credit raises the credit count by one. -/
theorem Records.creditOwn_credits (Q : Records V B P) (v : V) (r : Reg V B P)
    (a : V × Fin 3 × ℕ × P) : (Q.creditOwn v r a).credits = r.credits + 1 := rfl

namespace Network

variable (N : Network V) (Q : Records V B P)

/-! ## The issue -/

/-- The slots of sender `h` after one payment from its register `r`: the unit waits in the slot
of the side of the hand, unless that side leads to a collector. -/
def payOut (h : V) (r : Reg V B P) (o : Fin 3 → Option (ℕ × P)) : Fin 3 → Option (ℕ × P) :=
  if N.near h r.hand = none then o
  else Function.update o r.hand (some (r.sent r.hand + 1, Q.carry h r.hand r))

/-- One payment of sender `h` in the bank: its register makes the payment, the unit waits in the
slot of the side of the hand or goes to a collector. -/
def payBank (h : V) (b : Bank V B P) : Bank V B P where
  regs := Function.update b.regs h (Q.payReg h (b.regs h))
  mail := Function.update b.mail h (N.payOut Q h (b.regs h) (b.mail h))
  collected := b.collected + if N.near h (b.regs h).hand = none then 1 else 0

/-- The registers after one payment of `h`. -/
theorem payBank_regs (h : V) (b : Bank V B P) :
    (N.payBank Q h b).regs = Function.update b.regs h (Q.payReg h (b.regs h)) := rfl

/-- The slots after one payment of `h`. -/
theorem payBank_mail (h : V) (b : Bank V B P) :
    (N.payBank Q h b).mail = Function.update b.mail h (N.payOut Q h (b.regs h) (b.mail h)) := rfl

/-- The units collected after one payment of `h`. -/
theorem payBank_collected (h : V) (b : Bank V B P) :
    (N.payBank Q h b).collected
      = b.collected + if N.near h (b.regs h).hand = none then 1 else 0 := rfl

/-- The payments of two different senders commute. -/
theorem payBank_comm {h g : V} (hg : h ≠ g) (b : Bank V B P) :
    N.payBank Q g (N.payBank Q h b) = N.payBank Q h (N.payBank Q g b) := by
  refine Bank.ext ?_ ?_ ?_
  · simp only [payBank_regs, Function.update_of_ne hg, Function.update_of_ne hg.symm]
    exact Function.update_comm hg _ _ _
  · simp only [payBank_regs, payBank_mail, Function.update_of_ne hg,
      Function.update_of_ne hg.symm]
    exact Function.update_comm hg _ _ _
  · simp only [payBank_regs, payBank_collected, Function.update_of_ne hg,
      Function.update_of_ne hg.symm]
    omega

/-- Payments of `h` leave the register of every other register where it stands. -/
theorem iterate_payBank_regs_of_ne {h g : V} (hg : h ≠ g) (j : ℕ) (b : Bank V B P) :
    ((N.payBank Q h)^[j] b).regs g = b.regs g := by
  induction j generalizing b with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, ih, payBank_regs, Function.update_of_ne hg.symm]

/-- Payments of `h` leave the slots of every other register where they stand. -/
theorem iterate_payBank_mail_of_ne {h g : V} (hg : h ≠ g) (j : ℕ) (b : Bank V B P) :
    ((N.payBank Q h)^[j] b).mail g = b.mail g := by
  induction j generalizing b with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, ih, payBank_mail, Function.update_of_ne hg.symm]

/-- After `j` payments of `h` its register is the register after `j` payments. -/
theorem iterate_payBank_regs_self (h : V) (j : ℕ) (b : Bank V B P) :
    ((N.payBank Q h)^[j] b).regs h = (Q.payReg h)^[j] (b.regs h) := by
  induction j generalizing b with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, ih, Function.iterate_succ_apply, payBank_regs,
      Function.update_apply, if_pos rfl]

/-- The issue of sender `h`: `visits s` payments from its stock `s`, one after another. -/
def issue (h : V) (b : Bank V B P) : Bank V B P := (N.payBank Q h)^[visits (b.regs h).stock] b

/-- **Two senders commute.**  The issues of two different senders give the same bank in both
orders. -/
theorem issue_comm {h g : V} (hg : h ≠ g) (b : Bank V B P) :
    N.issue Q g (N.issue Q h b) = N.issue Q h (N.issue Q g b) := by
  have hc : Function.Commute (N.payBank Q g) (N.payBank Q h) := fun c => N.payBank_comm Q hg c
  have e1 : ((N.issue Q h b).regs g).stock = (b.regs g).stock := by
    show (((N.payBank Q h)^[visits (b.regs h).stock] b).regs g).stock = (b.regs g).stock
    rw [N.iterate_payBank_regs_of_ne Q hg]
  have e2 : ((N.issue Q g b).regs h).stock = (b.regs h).stock := by
    show (((N.payBank Q g)^[visits (b.regs g).stock] b).regs h).stock = (b.regs h).stock
    rw [N.iterate_payBank_regs_of_ne Q hg.symm]
  show (N.payBank Q g)^[visits ((N.issue Q h b).regs g).stock] (N.issue Q h b)
      = (N.payBank Q h)^[visits ((N.issue Q g b).regs h).stock] (N.issue Q g b)
  rw [e1, e2]
  exact hc.iterate_iterate _ _ b

/-! ## The receipt -/

/-- The unit that waits for receiver `v` behind the incoming gateway `g = (u, k)`, written with
the gateway as `(u, k, n, p)`. -/
def arrival (v : V) (b : Bank V B P) (g : V × Fin 3) : Option (V × Fin 3 × ℕ × P) :=
  if N.near g.1 g.2 = some v then (b.mail g.1 g.2).map (fun m => (g.1, g.2, m.1, m.2)) else none

/-- The arrivals at `v` in the order of its priority list. -/
def arrivals (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) :
    List (V × Fin 3 × ℕ × P) :=
  (prio v).filterMap (N.arrival v b)

/-- The receipt of receiver `v`: it takes its arrivals in the order of its priority list, and the
slots of the gateways that it reads are emptied. -/
def receive (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) : Bank V B P where
  regs := Function.update b.regs v ((N.arrivals prio v b).foldl (Q.creditOwn v) (b.regs v))
  mail u k := if N.near u k = some v ∧ (u, k) ∈ prio v then none else b.mail u k
  collected := b.collected

/-- The registers after the receipt of `v`. -/
theorem receive_regs (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) :
    (N.receive Q prio v b).regs
      = Function.update b.regs v ((N.arrivals prio v b).foldl (Q.creditOwn v) (b.regs v)) := rfl

/-- The slots after the receipt of `v`. -/
theorem receive_mail (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) (u : V)
    (k : Fin 3) :
    (N.receive Q prio v b).mail u k
      = if N.near u k = some v ∧ (u, k) ∈ prio v then none else b.mail u k := rfl

/-- The receipt of `w` changes no arrival at another receiver `v`. -/
theorem arrival_receive {v w : V} (hvw : v ≠ w) (prio : V → List (V × Fin 3))
    (b : Bank V B P) (g : V × Fin 3) :
    N.arrival v (N.receive Q prio w b) g = N.arrival v b g := by
  by_cases h1 : N.near g.1 g.2 = some v
  · have h2 : ¬ (N.near g.1 g.2 = some w ∧ (g.1, g.2) ∈ prio w) := fun h =>
      hvw (Option.some_inj.mp (h1.symm.trans h.1))
    simp only [arrival, if_pos h1, receive_mail, if_neg h2]
  · simp only [arrival, if_neg h1]

/-- The receipt of `w` changes no list of arrivals at another receiver `v`. -/
theorem arrivals_receive {v w : V} (hvw : v ≠ w) (prio : V → List (V × Fin 3))
    (b : Bank V B P) : N.arrivals prio v (N.receive Q prio w b) = N.arrivals prio v b := by
  unfold arrivals
  rw [show N.arrival v (N.receive Q prio w b) = N.arrival v b from
    funext (N.arrival_receive Q hvw prio b)]

/-- **Two receivers commute.**  The receipts of two different receivers give the same bank in
both orders. -/
theorem receive_comm {v w : V} (hvw : v ≠ w) (prio : V → List (V × Fin 3)) (b : Bank V B P) :
    N.receive Q prio w (N.receive Q prio v b) = N.receive Q prio v (N.receive Q prio w b) := by
  refine Bank.ext ?_ ?_ rfl
  · simp only [receive_regs, N.arrivals_receive Q hvw.symm, N.arrivals_receive Q hvw,
      Function.update_of_ne hvw, Function.update_of_ne hvw.symm]
    exact Function.update_comm hvw _ _ _
  · funext u k
    simp only [receive_mail]
    split_ifs <;> rfl

/-! ## A half-service in every order of independent work -/

/-- The issues of the senders in the order of the list `l`. -/
def issueAll (l : List V) (b : Bank V B P) : Bank V B P := l.foldl (fun b h => N.issue Q h b) b

/-- The receipts of the receivers in the order of the list `l`. -/
def receiveAll (prio : V → List (V × Fin 3)) (l : List V) (b : Bank V B P) : Bank V B P :=
  l.foldl (fun b v => N.receive Q prio v b) b

/-- A half-service: the senders of the list `senders` issue in its order, then the receivers of
the list `receivers` take their arrivals in its order. -/
def half (prio : V → List (V × Fin 3)) (senders receivers : List V) (b : Bank V B P) :
    Bank V B P :=
  N.receiveAll Q prio receivers (N.issueAll Q senders b)

/-- Every order of the senders gives the same bank. -/
theorem issueAll_perm {l₁ l₂ : List V} (hl : l₁.Perm l₂) (b : Bank V B P) :
    N.issueAll Q l₁ b = N.issueAll Q l₂ b :=
  hl.foldl_eq' (fun x _ y _ z => by
    by_cases e : x = y
    · subst e
      rfl
    · exact N.issue_comm Q e z) b

/-- Every order of the receivers gives the same bank. -/
theorem receiveAll_perm (prio : V → List (V × Fin 3)) {l₁ l₂ : List V} (hl : l₁.Perm l₂)
    (b : Bank V B P) : N.receiveAll Q prio l₁ b = N.receiveAll Q prio l₂ b :=
  hl.foldl_eq' (fun x _ y _ z => by
    by_cases e : x = y
    · subst e
      rfl
    · exact N.receive_comm Q e prio z) b

/-- **One half-service for every order of independent work.**  Two orders of the same senders and
two orders of the same receivers give the same bank: the same stocks, hands, counts, records and
journals at every register, the same units in flight and the same units collected. -/
theorem half_perm (prio : V → List (V × Fin 3)) {s₁ s₂ r₁ r₂ : List V} (hs : s₁.Perm s₂)
    (hr : r₁.Perm r₂) (b : Bank V B P) :
    N.half Q prio s₁ r₁ b = N.half Q prio s₂ r₂ b := by
  unfold half
  rw [N.issueAll_perm Q hs, N.receiveAll_perm Q prio hr]

end Network

/-- The list `l` names every register with the property `p` exactly once and no other register.
-/
def Enumerates (l : List V) (p : V → Prop) : Prop := l.Nodup ∧ ∀ x, x ∈ l ↔ p x

omit [DecidableEq V] in
/-- Two lists that name the same registers exactly once are rearrangements of each other. -/
theorem Enumerates.perm {l₁ l₂ : List V} {p : V → Prop} (h₁ : Enumerates l₁ p)
    (h₂ : Enumerates l₂ p) : l₁.Perm l₂ :=
  (List.perm_ext_iff_of_nodup h₁.1 h₂.1).mpr fun x => (h₁.2 x).trans (h₂.2 x).symm

/-- The lane that issues in half-service `n` when lane `first` issues first: the lanes alternate.
-/
def laneAt (first : Bool) (n : ℕ) : Bool := if n % 2 = 0 then first else !first

/-- A schedule of the lane rule: at half-service `n` from the bank `b` it lists every register of
the lane `laneAt first n` once as a sender and every register of the other lane once as a
receiver.  The lists may depend on `n` and on the bank. -/
def LaneSchedule (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V) :
    Prop :=
  ∀ n b, Enumerates (sched n b).1 (fun x => lane x = laneAt first n) ∧
    Enumerates (sched n b).2 (fun x => lane x ≠ laneAt first n)

namespace Network

variable (N : Network V) (Q : Records V B P)

/-! ## The whole service -/

/-- Half-service `n` of a service: the preparation `prep n` acts on the bank (grants, released
units, mounted requests), then the senders and the receivers that the schedule lists work in its
order. -/
def serve (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (sched : ℕ → Bank V B P → List V × List V) (n : ℕ) (b : Bank V B P) : Bank V B P :=
  N.half Q prio (sched n (prep n b)).1 (sched n (prep n b)).2 (prep n b)

/-- The bank after `n` half-services from the bank `b₀`, which holds the opening and any prepared
prefix of the history. -/
def history (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) : Bank V B P :=
  (List.range n).foldl (fun b m => N.serve Q prio prep sched m b) b₀

/-- The bank after no half-service is the bank at the start. -/
theorem history_zero (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) :
    N.history Q prio prep sched b₀ 0 = b₀ := rfl

/-- Half-service `n` turns the bank after `n` half-services into the bank after `n + 1`. -/
theorem history_succ (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) :
    N.history Q prio prep sched b₀ (n + 1)
      = N.serve Q prio prep sched n (N.history Q prio prep sched b₀ n) := by
  simp only [history, List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil]

/-- Two schedules of the lane rule give the same half-service. -/
theorem serve_eq (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) {sched₁ sched₂ : ℕ → Bank V B P → List V × List V}
    (h₁ : LaneSchedule lane first sched₁) (h₂ : LaneSchedule lane first sched₂) (n : ℕ)
    (b : Bank V B P) :
    N.serve Q prio prep sched₁ n b = N.serve Q prio prep sched₂ n b :=
  N.half_perm Q prio ((h₁ n (prep n b)).1.perm (h₂ n (prep n b)).1)
    ((h₁ n (prep n b)).2.perm (h₂ n (prep n b)).2) (prep n b)

/-- **One history under the lane rule.**  Fix the bank at the start (the opening and any prepared
prefix), the lane that issues first, the priority list of every receiver, the rule of records and
the preparation of every half-service.  Every two schedules that list, in each half-service, the
registers of the issuing lane once each as senders and the registers of the other lane once each
as receivers give the same bank after every half-service: the same journals, records, stocks,
hands and counts at every register. -/
theorem history_eq (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) {sched₁ sched₂ : ℕ → Bank V B P → List V × List V}
    (h₁ : LaneSchedule lane first sched₁) (h₂ : LaneSchedule lane first sched₂)
    (b₀ : Bank V B P) (n : ℕ) :
    N.history Q prio prep sched₁ b₀ n = N.history Q prio prep sched₂ b₀ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [history_succ, history_succ, ih]
    exact N.serve_eq Q prio prep lane first h₁ h₂ n _

/-! ## No line is revised -/

/-- A reflexive and transitive relation between two states of a register that every payment and
every credit respects. -/
structure Respects (ρ : Reg V B P → Reg V B P → Prop) : Prop where
  /-- Every state is related to itself. -/
  refl : ∀ r, ρ r r
  /-- The relation is transitive. -/
  trans : ∀ {r s t}, ρ r s → ρ s t → ρ r t
  /-- A payment respects the relation. -/
  pay : ∀ (h : V) (r : Reg V B P), ρ r (Q.payReg h r)
  /-- A credit respects the relation. -/
  credit : ∀ (v : V) (r : Reg V B P) (a : V × Fin 3 × ℕ × P), ρ r (Q.creditOwn v r a)

variable {N Q}

/-- A respected relation holds at every register across one payment. -/
theorem Respects.payBank {ρ : Reg V B P → Reg V B P → Prop} (hρ : Respects Q ρ) (h : V)
    (b : Bank V B P) (y : V) : ρ (b.regs y) ((N.payBank Q h b).regs y) := by
  rw [Network.payBank_regs, Function.update_apply]
  split_ifs with e
  · subst e
    exact hρ.pay _ _
  · exact hρ.refl _

/-- A respected relation holds at every register across the issue of a sender. -/
theorem Respects.issue {ρ : Reg V B P → Reg V B P → Prop} (hρ : Respects Q ρ) (h : V)
    (b : Bank V B P) (y : V) : ρ (b.regs y) ((N.issue Q h b).regs y) := by
  have key : ∀ (m : ℕ) (c : Bank V B P), ρ (c.regs y) (((N.payBank Q h)^[m] c).regs y) := by
    intro m
    induction m with
    | zero => exact fun c => hρ.refl _
    | succ m ih =>
      intro c
      rw [Function.iterate_succ_apply]
      exact hρ.trans (hρ.payBank h c y) (ih _)
  exact key _ b

/-- A respected relation holds at every register across the receipt of a receiver. -/
theorem Respects.receive {ρ : Reg V B P → Reg V B P → Prop} (hρ : Respects Q ρ)
    (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) (y : V) :
    ρ (b.regs y) ((N.receive Q prio v b).regs y) := by
  have key : ∀ (l : List (V × Fin 3 × ℕ × P)) (r : Reg V B P),
      ρ r (l.foldl (Q.creditOwn v) r) := by
    intro l
    induction l with
    | nil => exact fun r => hρ.refl r
    | cons a l ih => exact fun r => hρ.trans (hρ.credit v r a) (ih _)
  rw [Network.receive_regs, Function.update_apply]
  split_ifs with e
  · subst e
    exact key _ _
  · exact hρ.refl _

/-- A respected relation holds at every register across a half-service. -/
theorem Respects.half {ρ : Reg V B P → Reg V B P → Prop} (hρ : Respects Q ρ)
    (prio : V → List (V × Fin 3)) (s r : List V) (b : Bank V B P) (y : V) :
    ρ (b.regs y) ((N.half Q prio s r b).regs y) := by
  have hs : ∀ (l : List V) (c : Bank V B P), ρ (c.regs y) ((N.issueAll Q l c).regs y) := by
    intro l
    induction l with
    | nil => exact fun c => hρ.refl _
    | cons h l ih => exact fun c => hρ.trans (hρ.issue h c y) (ih _)
  have hr : ∀ (l : List V) (c : Bank V B P),
      ρ (c.regs y) ((N.receiveAll Q prio l c).regs y) := by
    intro l
    induction l with
    | nil => exact fun c => hρ.refl _
    | cons v l ih => exact fun c => hρ.trans (hρ.receive prio v c y) (ih _)
  exact hρ.trans (hs s b) (hr r _)

/-- A respected relation that the preparation respects holds at every register from the bank at
the start to the bank after every half-service. -/
theorem Respects.history {ρ : Reg V B P → Reg V B P → Prop} (hρ : Respects Q ρ)
    (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (hprep : ∀ n b y, ρ (b.regs y) ((prep n b).regs y))
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) (y : V) :
    ρ (b₀.regs y) ((N.history Q prio prep sched b₀ n).regs y) := by
  induction n with
  | zero => exact hρ.refl _
  | succ n ih =>
    rw [Network.history_succ]
    exact hρ.trans ih (hρ.trans (hprep n _ y) (hρ.half prio _ _ _ y))

variable (N Q)

omit [DecidableEq V] in
/-- Payments and credits append to the journal. -/
theorem journal_respects : Respects Q (fun r r' => r.journal <+: r'.journal) where
  refl _ := List.prefix_refl _
  trans h₁ h₂ := h₁.trans h₂
  pay _ _ := List.prefix_append _ _
  credit _ _ _ := List.prefix_append _ _

/-- **No line is revised.**  If the preparation revises no line, the journal of every register
after any number of half-services begins with its journal at the start. -/
theorem journal_prefix_history (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V B P → Bank V B P)
    (hprep : ∀ n b y, (b.regs y).journal <+: ((prep n b).regs y).journal)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) (y : V) :
    (b₀.regs y).journal <+: ((N.history Q prio prep sched b₀ n).regs y).journal :=
  (journal_respects Q).history prio prep hprep sched b₀ n y

/-- **Records only grow.**  If the rule of records only extends records at a debit and at a
credit, in a preorder of records, and the preparation does as well, the records of every register
after any number of half-services extend its records at the start. -/
theorem book_le_history [Preorder B]
    (hdebit : ∀ h k (r : Reg V B P), r.book ≤ Q.onDebit h k r)
    (hcredit : ∀ v u k p (r : Reg V B P), r.book ≤ Q.onCredit v u k p r)
    (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (hprep : ∀ n b y, (b.regs y).book ≤ ((prep n b).regs y).book)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) (y : V) :
    (b₀.regs y).book ≤ ((N.history Q prio prep sched b₀ n).regs y).book := by
  have hρ : Respects Q (fun r r' => r.book ≤ r'.book) :=
    { refl := fun r => le_refl r.book
      trans := fun h₁ h₂ => le_trans h₁ h₂
      pay := fun h r => hdebit h r.hand r
      credit := fun v r a => hcredit v a.1 a.2.1 a.2.2.2 r }
  exact hρ.history prio prep hprep sched b₀ n y

/-! ## What a payment reads -/

omit [DecidableEq V] in
/-- **No payment depends on the clock or on the records.**  Two registers with the same stock,
hand and counts are left with the same stock, hand and counts by the same number of payments, and
payments leave the credit count where it stands. -/
theorem payReg_counts (h : V) (m : ℕ) (r r' : Reg V B P) (hs : r.stock = r'.stock)
    (hh : r.hand = r'.hand) (hd : r.sent = r'.sent) :
    ((Q.payReg h)^[m] r).stock = ((Q.payReg h)^[m] r').stock
      ∧ ((Q.payReg h)^[m] r).hand = ((Q.payReg h)^[m] r').hand
      ∧ ((Q.payReg h)^[m] r).sent = ((Q.payReg h)^[m] r').sent
      ∧ ((Q.payReg h)^[m] r).credits = r.credits := by
  induction m generalizing r r' with
  | zero => exact ⟨hs, hh, hd, rfl⟩
  | succ m ih =>
    simp only [Function.iterate_succ_apply]
    obtain ⟨a, b, c, d⟩ := ih (Q.payReg h r) (Q.payReg h r')
      (by show r.stock - 1 = r'.stock - 1; rw [hs])
      (by show r.hand + 1 = r'.hand + 1; rw [hh])
      (by
        show Function.update r.sent r.hand (r.sent r.hand + 1)
          = Function.update r'.sent r'.hand (r'.sent r'.hand + 1)
        rw [hh, hd])
    exact ⟨a, b, c, d⟩

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.issue_comm
#print axioms OPH.PayRule.Network.receive_comm
#print axioms OPH.PayRule.Network.half_perm
#print axioms OPH.PayRule.Network.history_eq
#print axioms OPH.PayRule.Network.journal_prefix_history
#print axioms OPH.PayRule.Network.book_le_history
#print axioms OPH.PayRule.Network.payReg_counts
