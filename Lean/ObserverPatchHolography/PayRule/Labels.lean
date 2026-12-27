import ObserverPatchHolography.PayRule.Lanes
import Mathlib.Util.AssertNoSorry

/-!
# The repair law: the rule of records, its stamps, and competing orders outside the lane rule

WHAT IS READ.  The registers, rules of records and banks of `ObserverPatchHolography.PayRule.Lanes`.
A register keeps a stock, a hand, its payment counts, its credit count, its records and its journal.
Here a payment is one step (`Network.payNow`): the payer writes its debit, and the receiver behind
the side of its hand writes its credit at once, or a collector keeps the unit.  This is a payment of
a legal sequence in the sense of `ObserverPatchHolography.PayRule.Settlement`, now with records.

THE RULE OF RECORDS (`Labels.rule`).  The records of a register (`Labels.Book`) are its set of source
labels, its pages, one reader count for each of the two readers Ada and Bea, the originals that Ada
offered to Bea and Bea has not yet confirmed, and Ada's acknowledgements.  A page (`Labels.Page`)
names a pair of source labels, its writer and the writer's credit count.  With a unit travel the
payer's labels and pages, its reader counts, and on a direct payment of Ada to Bea the offer of Ada's
pages, on a direct payment of Bea to Ada the confirmation of the offered originals.  At a credit the
receiver takes the union of its labels with the payer's; if this union is a set of exactly two
labels for the first time and the receiver holds no page for that pair, the receiver seals a page
for the pair, stamped with its credit count after the credit; then it copies every page whose pair
it lacks, and a page that it holds stays as it is.  The receiver merges each reader count by taking
the larger.  At a credit of Bea for a payment of Ada she keeps Ada's offer; at a credit of Ada for a
payment of Bea, Ada appends an acknowledgement of every confirmed original, stamped with her credit
count after the credit.  A reader's payload carries the larger of its stored count and its own credit
count.

WHAT IS ASSUMED.  Readings of the paper that it leaves open and that this module fixes: at one
credit the seal comes before the copies (a register that seals keeps its own page for its pair);
Bea keeps the latest offer until her next direct payment to Ada, whose debit empties it; a stamp is
the credit count after the credit that writes it.  The statements of `stamps` and of the competing
orders do not depend on these choices.

WHAT IS PROVED.
* `Network.counts_payNow`, `Network.counts_runNow`: for every rule of records, the stocks, hands,
  payment counts and units collected after atomic payments are those of
  `ObserverPatchHolography.PayRule.Settlement`.
* `Network.counts_eq_of_complete` (what the proofs leave, part (a), first sentences): for every rule
  of records, two complete legal sequences from one bank end with the same stocks, hands, payment
  counts and units collected, whatever their order.
* `Labels.trio_two_orders`, `Labels.trio_settled_orders` (part (a), the example of the registers
  `X`, `Y`, `Z`): `X` and `Y` hold two units, the hand of `X` shows `Y`, the hand of `Y` shows `Z`,
  and `X` holds a label that `Y` lacks.  Both orders of the two payments are legal and end with the
  same stocks, hands, payment counts, credit counts and units collected; if `X` pays first, the credit
  line of `Z` carries the label of `X`, and if `Y` pays first, it carries none.  Continued to
  settlement, both orders are complete, end in the same counts, and leave `Z` with different labels.
* `Labels.pages_credit`, `Labels.acks_credit`, `Labels.debit_book` (the clock of a register, part (d),
  last sentence): a page that a credit adds is a copy of a page that travelled with the unit, or the
  receiver's seal, stamped with its credit count after the credit; an acknowledgement is added only at
  a credit of Ada for a payment of Bea, stamped with Ada's credit count after that credit; a debit
  adds no page and no acknowledgement.  `Labels.credit_book_congr`, `Labels.carry_congr`: the records
  read the credit count nowhere else than in these stamps and in the reader counts: two registers with
  the same book get books after the same credit that agree in labels, reader counts and offers, in
  their pages up to the stamps and in the acknowledged originals, and the payload of a payment reads
  the payer's credit count only in the reader count of a payer that is a reader.
* `Labels.history_eq_rule`: the theorem of one history under the lane rule holds for this rule.

A position in a list of payments is a work index.  It is no time of any observer.  A credit count
is the register's own count of receipts.
-/

namespace OPH.PayRule

variable {V B P : Type*} [DecidableEq V]

/-! ## Atomic payments with records -/

/-- The stocks, hands, payment counts and units collected of a bank, read as a state of the atomic
payments of `ObserverPatchHolography.PayRule.Settlement`. -/
def Bank.counts (b : Bank V B P) : State V where
  stock x := (b.regs x).stock
  hand x := (b.regs x).hand
  sent x := (b.regs x).sent
  collected := b.collected

namespace Network

variable (N : Network V) (Q : Records V B P)

/-- The registers after the debit of `h` and before any credit: the register of `h` has paid, every
other register is as it was. -/
def debitRegs (b : Bank V B P) (h : V) : V → Reg V B P :=
  fun x => if x = h then Q.payReg h (b.regs h) else b.regs x

/-- One atomic payment with records.  Register `h` pays one unit through the side `k` its hand shows
and appends its debit line.  If the side leads to a working register `v`, then `v` at once appends
the credit line of the same contact (payer `h`, side `k`, ordinal of the payment on that side,
payload) and changes its records by the rule; if it leads to a collector, the collector keeps the
unit. -/
def payNow (b : Bank V B P) (h : V) : Bank V B P :=
  match N.near h (b.regs h).hand with
  | none =>
    { regs := debitRegs Q b h
      mail := b.mail
      collected := b.collected + 1 }
  | some v =>
    { regs := fun x => if x = v then
          Q.creditOwn v (debitRegs Q b h v)
            (h, (b.regs h).hand, (b.regs h).sent (b.regs h).hand + 1,
              Q.carry h (b.regs h).hand (b.regs h))
        else debitRegs Q b h x
      mail := b.mail
      collected := b.collected }

/-- The bank after the registers of the list `l` pay, one after another, each payment atomic. -/
def runNow (b : Bank V B P) (l : List V) : Bank V B P := l.foldl (N.payNow Q) b

omit [DecidableEq V] in
/-- Raising the value of a count at one side by one is adding one at that side. -/
theorem update_succ (f : Fin 3 → ℕ) (a k : Fin 3) :
    Function.update f a (f a + 1) k = f k + if k = a then 1 else 0 := by
  by_cases e : k = a
  · subst e
    simp
  · rw [Function.update_of_ne e, if_neg e, Nat.add_zero]

/-- The stock, hand and counts of a register after the debit of `h`. -/
theorem debitRegs_counts (b : Bank V B P) (h x : V) :
    (debitRegs Q b h x).stock = (if x = h then (b.regs x).stock - 1 else (b.regs x).stock)
      ∧ (debitRegs Q b h x).hand = (if x = h then (b.regs h).hand + 1 else (b.regs x).hand)
      ∧ ∀ k, (debitRegs Q b h x).sent k
        = (b.regs x).sent k + (if x = h then (if k = (b.regs h).hand then 1 else 0) else 0) := by
  by_cases e : x = h
  · subst e
    refine ⟨?_, ?_, fun k => ?_⟩
    · show (if x = x then Q.payReg x (b.regs x) else b.regs x).stock = _
      rw [if_pos rfl, if_pos rfl]
      rfl
    · show (if x = x then Q.payReg x (b.regs x) else b.regs x).hand = _
      rw [if_pos rfl, if_pos rfl]
      rfl
    · show (if x = x then Q.payReg x (b.regs x) else b.regs x).sent k = _
      rw [if_pos rfl, if_pos rfl]
      exact update_succ _ _ _
  · refine ⟨?_, ?_, fun k => ?_⟩
    · show (if x = h then Q.payReg h (b.regs h) else b.regs x).stock = _
      rw [if_neg e, if_neg e]
    · show (if x = h then Q.payReg h (b.regs h) else b.regs x).hand = _
      rw [if_neg e, if_neg e]
    · show (if x = h then Q.payReg h (b.regs h) else b.regs x).sent k = _
      rw [if_neg e, if_neg e, Nat.add_zero]

/-- **An atomic payment with records changes the counts as the atomic model does.**  For every rule
of records, the stocks, hands, payment counts and units collected after one payment of `h` are those
of `Network.pay`. -/
theorem counts_payNow (b : Bank V B P) (h : V) : (N.payNow Q b h).counts = N.pay b.counts h := by
  cases hn : N.near h (b.regs h).hand with
  | none =>
    have e : N.payNow Q b h = ⟨debitRegs Q b h, b.mail, b.collected + 1⟩ := by
      unfold payNow
      rw [hn]
    rw [e]
    refine State.ext ?_ ?_ ?_ ?_
    · funext x
      show (debitRegs Q b h x).stock
        = (if x = h then (b.regs x).stock - 1 else (b.regs x).stock)
          + (if N.near h (b.regs h).hand = some x then 1 else 0)
      rw [hn, if_neg (Option.some_ne_none x).symm, Nat.add_zero]
      exact (debitRegs_counts Q b h x).1
    · funext x
      exact (debitRegs_counts Q b h x).2.1
    · funext x k
      exact (debitRegs_counts Q b h x).2.2 k
    · show b.collected + 1 = b.collected + if N.near h (b.regs h).hand = none then 1 else 0
      rw [hn, if_pos rfl]
  | some v =>
    have e : N.payNow Q b h = ⟨fun x => if x = v then
          Q.creditOwn v (debitRegs Q b h v)
            (h, (b.regs h).hand, (b.regs h).sent (b.regs h).hand + 1,
              Q.carry h (b.regs h).hand (b.regs h))
        else debitRegs Q b h x, b.mail, b.collected⟩ := by
      unfold payNow
      rw [hn]
    rw [e]
    refine State.ext ?_ ?_ ?_ ?_
    · funext x
      show (if x = v then Q.creditOwn v (debitRegs Q b h v) _ else debitRegs Q b h x).stock
        = (if x = h then (b.regs x).stock - 1 else (b.regs x).stock)
          + (if N.near h (b.regs h).hand = some x then 1 else 0)
      rw [hn]
      by_cases ev : x = v
      · subst ev
        rw [if_pos rfl, if_pos rfl]
        show (debitRegs Q b h x).stock + 1 = _
        rw [(debitRegs_counts Q b h x).1]
      · rw [if_neg ev, if_neg (fun e => ev (Option.some_inj.mp e).symm), Nat.add_zero]
        exact (debitRegs_counts Q b h x).1
    · funext x
      show (if x = v then Q.creditOwn v (debitRegs Q b h v) _ else debitRegs Q b h x).hand
        = if x = h then (b.regs h).hand + 1 else (b.regs x).hand
      by_cases ev : x = v
      · subst ev
        rw [if_pos rfl]
        exact (debitRegs_counts Q b h x).2.1
      · rw [if_neg ev]
        exact (debitRegs_counts Q b h x).2.1
    · funext x k
      show (if x = v then Q.creditOwn v (debitRegs Q b h v) _ else debitRegs Q b h x).sent k
        = (b.regs x).sent k + (if x = h then (if k = (b.regs h).hand then 1 else 0) else 0)
      by_cases ev : x = v
      · subst ev
        rw [if_pos rfl]
        exact (debitRegs_counts Q b h x).2.2 k
      · rw [if_neg ev]
        exact (debitRegs_counts Q b h x).2.2 k
    · show b.collected = b.collected + if N.near h (b.regs h).hand = none then 1 else 0
      rw [hn, if_neg (Option.some_ne_none v), Nat.add_zero]

/-- The atomic payments of a list change the counts as the atomic model does. -/
theorem counts_runNow (b : Bank V B P) (l : List V) :
    (N.runNow Q b l).counts = N.run b.counts l := by
  induction l generalizing b with
  | nil => rfl
  | cons h l ih =>
    show (N.runNow Q (N.payNow Q b h) l).counts = N.run (N.pay b.counts h) l
    rw [ih, counts_payNow]

/-- **Every legal order keeps every count.**  For every rule of records, two complete legal
sequences of atomic payments from one bank end with the same stocks, hands, payment counts through
every side and units collected, whatever the order of the payments. -/
theorem counts_eq_of_complete {b : Bank V B P} {l₁ l₂ : List V}
    (h₁ : N.Complete b.counts l₁) (h₂ : N.Complete b.counts l₂) :
    (N.runNow Q b l₁).counts = (N.runNow Q b l₂).counts := by
  rw [counts_runNow, counts_runNow]
  exact N.complete_run_eq h₁ h₂

end Network

/-! ## The rule of labels, pages, reader counts, offers and acknowledgements -/

namespace Labels

/-- A page: an original that names a pair of source labels, its writer and the writer's credit
count at the seal. -/
structure Page (V L : Type*) where
  /-- The two source labels that the page names. -/
  pair : Finset L
  /-- The register that sealed the page. -/
  writer : V
  /-- The writer's credit count after the credit at which it sealed the page. -/
  stamp : ℕ

/-- An acknowledgement that Ada holds: an original that Bea confirmed, and Ada's credit count after
the credit of the return. -/
structure Ack (V L : Type*) where
  /-- The confirmed original. -/
  page : Page V L
  /-- Ada's credit count after the credit of Bea's confirming payment. -/
  stamp : ℕ

/-- The records of one register under the rule. -/
structure Book (V L : Type*) where
  /-- The source labels that have reached the register. -/
  labels : Finset L
  /-- The pages it keeps, one for each pair of sources, the first it wrote or received. -/
  pages : List (Page V L)
  /-- The highest credit count of Ada that has reached it. -/
  seenAda : ℕ
  /-- The highest credit count of Bea that has reached it. -/
  seenBea : ℕ
  /-- (Bea) The originals of Ada's latest offer, not yet confirmed. -/
  offered : List (Page V L)
  /-- (Ada) Her acknowledgements. -/
  acks : List (Ack V L)

/-- What travels with a unit. -/
structure Payload (V L : Type*) where
  /-- The payer's labels. -/
  labels : Finset L
  /-- The payer's pages. -/
  pages : List (Page V L)
  /-- The payer's count of Ada. -/
  seenAda : ℕ
  /-- The payer's count of Bea. -/
  seenBea : ℕ
  /-- On a direct payment of Ada to Bea: the pages Ada offers. -/
  offer : List (Page V L)
  /-- On a direct payment of Bea to Ada: the originals Bea confirms. -/
  confirm : List (Page V L)

variable {V L : Type*} [DecidableEq V] [DecidableEq L]

/-- Whether a list of pages holds a page for the pair `s`. -/
def holdsPair (pages : List (Page V L)) (s : Finset L) : Bool :=
  pages.any (fun q => decide (q.pair = s))

/-- The pages after copying, in their order, the pages of `theirs` whose pair is not yet held.  A
page that is held stays as it is. -/
def copyPages (mine theirs : List (Page V L)) : List (Page V L) :=
  theirs.foldl (fun acc pg => if holdsPair acc pg.pair then acc else acc ++ [pg]) mine

/-- The seal at a credit of register `v` whose labels change from `old` to `new` and whose credit
count after the credit is `c`: if `new` is for the first time a set of exactly two labels and no
page for that pair is held, a page for the pair is sealed with writer `v` and stamp `c`. -/
def sealPage (v : V) (c : ℕ) (old new : Finset L) (pages : List (Page V L)) : List (Page V L) :=
  if old.card < 2 ∧ new.card = 2 ∧ holdsPair pages new = false then pages ++ [⟨new, v, c⟩]
  else pages

/-- **The rule of records of the repair law** on the network `N` with the readers `ada` and `bea`:
labels by union, a seal when the labels first form a pair, one page per pair, reader counts merged
by the larger, Ada's offers on her direct payments to Bea, Bea's confirmations on her next direct
payment to Ada, and Ada's acknowledgements stamped with her credit count. -/
def rule (N : Network V) (ada bea : V) : Records V (Book V L) (Payload V L) where
  carry h k r :=
    { labels := r.book.labels
      pages := r.book.pages
      seenAda := if h = ada then max r.book.seenAda r.credits else r.book.seenAda
      seenBea := if h = bea then max r.book.seenBea r.credits else r.book.seenBea
      offer := if h = ada ∧ N.near h k = some bea then r.book.pages else []
      confirm := if h = bea ∧ N.near h k = some ada then r.book.offered else [] }
  onDebit h k r :=
    if h = bea ∧ N.near h k = some ada then { r.book with offered := [] } else r.book
  onCredit v u _ p r :=
    { labels := r.book.labels ∪ p.labels
      pages := copyPages (sealPage v (r.credits + 1) r.book.labels (r.book.labels ∪ p.labels)
        r.book.pages) p.pages
      seenAda := max r.book.seenAda p.seenAda
      seenBea := max r.book.seenBea p.seenBea
      offered := if v = bea ∧ u = ada then p.offer else r.book.offered
      acks := if v = ada ∧ u = bea
        then r.book.acks ++ p.confirm.map (fun pg => ⟨pg, r.credits + 1⟩) else r.book.acks }

/-! ### Where the credit count enters the records -/

omit [DecidableEq V] in
/-- Copying appends to the pages that are held, and every appended page is one of the pages copied
from. -/
theorem copyPages_append : ∀ (theirs mine : List (Page V L)),
    ∃ added, copyPages mine theirs = mine ++ added ∧ ∀ pg ∈ added, pg ∈ theirs := by
  intro theirs
  induction theirs with
  | nil => exact fun mine => ⟨[], by simp [copyPages], by simp⟩
  | cons q t ih =>
    intro mine
    by_cases hq : holdsPair mine q.pair = true
    · obtain ⟨added, e, hm⟩ := ih mine
      refine ⟨added, ?_, fun pg hpg => List.mem_cons_of_mem q (hm pg hpg)⟩
      show List.foldl _ (if holdsPair mine q.pair then mine else mine ++ [q]) t = _
      rw [if_pos hq]
      exact e
    · obtain ⟨added, e, hm⟩ := ih (mine ++ [q])
      refine ⟨q :: added, ?_, ?_⟩
      · show List.foldl _ (if holdsPair mine q.pair then mine else mine ++ [q]) t = _
        rw [if_neg hq, show mine ++ q :: added = mine ++ [q] ++ added by simp]
        exact e
      · intro pg hpg
        rcases List.mem_cons.mp hpg with h | h
        · rw [h]
          exact List.mem_cons_self
        · exact List.mem_cons_of_mem q (hm pg h)

/-- **A seal stamps the writer's credit count.**  At a credit of register `v`, the pages of `v` grow
by appended pages only, and every appended page is a copy of a page that travelled with the unit, or
the page that `v` seals: it names the labels of `v` after the credit, its writer `v` and the credit
count of `v` after the credit. -/
theorem pages_credit (N : Network V) (ada bea v : V) (r : Reg V (Book V L) (Payload V L))
    (a : V × Fin 3 × ℕ × Payload V L) :
    ∃ added, ((rule N ada bea).creditOwn v r a).book.pages = r.book.pages ++ added
      ∧ ∀ pg ∈ added, pg ∈ a.2.2.2.pages
        ∨ (pg.pair = ((rule N ada bea).creditOwn v r a).book.labels ∧ pg.writer = v
          ∧ pg.stamp = ((rule N ada bea).creditOwn v r a).credits) := by
  obtain ⟨added, e, hm⟩ := copyPages_append a.2.2.2.pages
    (sealPage v (r.credits + 1) r.book.labels (r.book.labels ∪ a.2.2.2.labels) r.book.pages)
  show ∃ added', copyPages (sealPage v (r.credits + 1) r.book.labels (r.book.labels ∪ a.2.2.2.labels)
      r.book.pages) a.2.2.2.pages = r.book.pages ++ added'
    ∧ ∀ pg ∈ added', pg ∈ a.2.2.2.pages
      ∨ (pg.pair = r.book.labels ∪ a.2.2.2.labels ∧ pg.writer = v ∧ pg.stamp = r.credits + 1)
  rw [e]
  unfold sealPage
  split_ifs
  · refine ⟨⟨r.book.labels ∪ a.2.2.2.labels, v, r.credits + 1⟩ :: added, by simp, ?_⟩
    intro pg hpg
    rcases List.mem_cons.mp hpg with h | h
    · exact Or.inr ⟨by rw [h], by rw [h], by rw [h]⟩
    · exact Or.inl (hm pg h)
  · exact ⟨added, rfl, fun pg hpg => Or.inl (hm pg hpg)⟩

/-- **An acknowledgement stamps Ada's credit count.**  At a credit of register `v`, the
acknowledgements of `v` grow by appended ones only, and an acknowledgement is appended only at a
credit of Ada for a payment of Bea: it names an original that Bea confirmed with that payment and
carries Ada's credit count after the credit. -/
theorem acks_credit (N : Network V) (ada bea v : V) (r : Reg V (Book V L) (Payload V L))
    (a : V × Fin 3 × ℕ × Payload V L) :
    ∃ added, ((rule N ada bea).creditOwn v r a).book.acks = r.book.acks ++ added
      ∧ ∀ ak ∈ added, v = ada ∧ a.1 = bea ∧ ak.page ∈ a.2.2.2.confirm
        ∧ ak.stamp = ((rule N ada bea).creditOwn v r a).credits := by
  show ∃ added, (if v = ada ∧ a.1 = bea
      then r.book.acks ++ a.2.2.2.confirm.map (fun pg => (⟨pg, r.credits + 1⟩ : Ack V L))
      else r.book.acks) = r.book.acks ++ added
    ∧ ∀ ak ∈ added, v = ada ∧ a.1 = bea ∧ ak.page ∈ a.2.2.2.confirm ∧ ak.stamp = r.credits + 1
  split_ifs with hva
  · refine ⟨_, rfl, fun ak hak => ?_⟩
    obtain ⟨pg, hpg, rfl⟩ := List.mem_map.mp hak
    exact ⟨hva.1, hva.2, hpg, rfl⟩
  · exact ⟨[], by simp, by simp⟩

/-- **A debit writes no stamp.**  A debit leaves the labels, the pages, the reader counts and the
acknowledgements of the payer as they are. -/
theorem debit_book (N : Network V) (ada bea h : V) (r : Reg V (Book V L) (Payload V L)) :
    ((rule (L := L) N ada bea).payReg h r).book.labels = r.book.labels
      ∧ ((rule (L := L) N ada bea).payReg h r).book.pages = r.book.pages
      ∧ ((rule (L := L) N ada bea).payReg h r).book.seenAda = r.book.seenAda
      ∧ ((rule (L := L) N ada bea).payReg h r).book.seenBea = r.book.seenBea
      ∧ ((rule (L := L) N ada bea).payReg h r).book.acks = r.book.acks := by
  have e : ((rule (L := L) N ada bea).payReg h r).book
      = if h = bea ∧ N.near h r.hand = some ada then { r.book with offered := [] } else r.book :=
    rfl
  rw [e]
  split_ifs <;> exact ⟨rfl, rfl, rfl, rfl, rfl⟩

/-- The pair and the writer of a page: the page without its stamp. -/
def Page.unstamped (pg : Page V L) : Finset L × V := (pg.pair, pg.writer)

omit [DecidableEq V] in
/-- Two lists of pages with the same pairs and writers answer every question about a held pair
alike. -/
theorem holdsPair_congr {A A' : List (Page V L)} (h : A.map Page.unstamped = A'.map Page.unstamped)
    (s : Finset L) : holdsPair A s = holdsPair A' s := by
  induction A generalizing A' with
  | nil =>
    cases A' with
    | nil => rfl
    | cons _ _ => simp at h
  | cons q t ih =>
    cases A' with
    | nil => simp at h
    | cons q' t' =>
      simp only [List.map_cons, List.cons.injEq] at h
      have hq : q.pair = q'.pair := congrArg Prod.fst h.1
      show (decide (q.pair = s) || holdsPair t s) = (decide (q'.pair = s) || holdsPair t' s)
      rw [hq, ih h.2]

omit [DecidableEq V] in
/-- Copying the same pages onto two lists with the same pairs and writers gives two lists with the
same pairs and writers. -/
theorem copyPages_congr : ∀ (theirs : List (Page V L)) {A A' : List (Page V L)},
    A.map Page.unstamped = A'.map Page.unstamped →
      (copyPages A theirs).map Page.unstamped = (copyPages A' theirs).map Page.unstamped := by
  intro theirs
  induction theirs with
  | nil => exact fun h => h
  | cons q t ih =>
    intro A A' h
    show (List.foldl _ (if holdsPair A q.pair then A else A ++ [q]) t).map Page.unstamped
      = (List.foldl _ (if holdsPair A' q.pair then A' else A' ++ [q]) t).map Page.unstamped
    rw [holdsPair_congr h q.pair]
    split_ifs
    · exact ih h
    · exact ih (by rw [List.map_append, List.map_append, h])

/-- **The records read the credit count only in the stamps.**  Two registers that hold the same
records get, at the same credit, records with the same labels, the same reader counts and the same
offer, pages with the same pairs and writers, and acknowledgements of the same originals: the credit
count of the receiver enters only the stamps. -/
theorem credit_book_congr (N : Network V) (ada bea v : V) {r r' : Reg V (Book V L) (Payload V L)}
    (hb : r.book = r'.book) (a : V × Fin 3 × ℕ × Payload V L) :
    ((rule N ada bea).creditOwn v r a).book.labels = ((rule N ada bea).creditOwn v r' a).book.labels
      ∧ ((rule N ada bea).creditOwn v r a).book.seenAda
        = ((rule N ada bea).creditOwn v r' a).book.seenAda
      ∧ ((rule N ada bea).creditOwn v r a).book.seenBea
        = ((rule N ada bea).creditOwn v r' a).book.seenBea
      ∧ ((rule N ada bea).creditOwn v r a).book.offered
        = ((rule N ada bea).creditOwn v r' a).book.offered
      ∧ ((rule N ada bea).creditOwn v r a).book.pages.map Page.unstamped
        = ((rule N ada bea).creditOwn v r' a).book.pages.map Page.unstamped
      ∧ ((rule N ada bea).creditOwn v r a).book.acks.map Ack.page
        = ((rule N ada bea).creditOwn v r' a).book.acks.map Ack.page := by
  refine ⟨by show r.book.labels ∪ _ = r'.book.labels ∪ _; rw [hb],
    by show max r.book.seenAda _ = max r'.book.seenAda _; rw [hb],
    by show max r.book.seenBea _ = max r'.book.seenBea _; rw [hb],
    by show (if v = bea ∧ a.1 = ada then _ else r.book.offered) = (if _ then _ else r'.book.offered)
       rw [hb], ?_, ?_⟩
  · show (copyPages (sealPage v (r.credits + 1) r.book.labels (r.book.labels ∪ a.2.2.2.labels)
        r.book.pages) a.2.2.2.pages).map Page.unstamped
      = (copyPages (sealPage v (r'.credits + 1) r'.book.labels (r'.book.labels ∪ a.2.2.2.labels)
        r'.book.pages) a.2.2.2.pages).map Page.unstamped
    apply copyPages_congr
    rw [← hb]
    unfold sealPage
    split_ifs <;> simp [Page.unstamped]
  · show (if v = ada ∧ a.1 = bea
        then r.book.acks ++ a.2.2.2.confirm.map (fun pg => (⟨pg, r.credits + 1⟩ : Ack V L))
        else r.book.acks).map Ack.page
      = (if v = ada ∧ a.1 = bea
        then r'.book.acks ++ a.2.2.2.confirm.map (fun pg => (⟨pg, r'.credits + 1⟩ : Ack V L))
        else r'.book.acks).map Ack.page
    rw [← hb]
    split_ifs <;> simp [List.map_append, List.map_map, Function.comp_def]

/-- **A payload reads the payer's credit count only in a reader count.**  Two registers with the same
records send, through the same side, payloads with the same labels, pages, offer and confirmation,
and with the same reader counts unless the payer is that reader; a reader's payload carries the
larger of its stored count and its own credit count. -/
theorem carry_congr (N : Network V) (ada bea h : V) (k : Fin 3)
    {r r' : Reg V (Book V L) (Payload V L)} (hb : r.book = r'.book) :
    ((rule (L := L) N ada bea).carry h k r).labels = ((rule N ada bea).carry h k r').labels
      ∧ ((rule (L := L) N ada bea).carry h k r).pages = ((rule N ada bea).carry h k r').pages
      ∧ ((rule (L := L) N ada bea).carry h k r).offer = ((rule N ada bea).carry h k r').offer
      ∧ ((rule (L := L) N ada bea).carry h k r).confirm = ((rule N ada bea).carry h k r').confirm
      ∧ (h ≠ ada → ((rule (L := L) N ada bea).carry h k r).seenAda
          = ((rule N ada bea).carry h k r').seenAda)
      ∧ (h ≠ bea → ((rule (L := L) N ada bea).carry h k r).seenBea
          = ((rule N ada bea).carry h k r').seenBea)
      ∧ ((rule (L := L) N ada bea).carry ada k r).seenAda = max r.book.seenAda r.credits
      ∧ ((rule (L := L) N ada bea).carry bea k r).seenBea = max r.book.seenBea r.credits := by
  refine ⟨by show r.book.labels = r'.book.labels; rw [hb],
    by show r.book.pages = r'.book.pages; rw [hb],
    by show (if _ then r.book.pages else []) = (if _ then r'.book.pages else []); rw [hb],
    by show (if _ then r.book.offered else []) = (if _ then r'.book.offered else []); rw [hb],
    fun hh => ?_, fun hh => ?_, ?_, ?_⟩
  · show (if h = ada then _ else r.book.seenAda) = (if h = ada then _ else r'.book.seenAda)
    rw [if_neg hh, if_neg hh, hb]
  · show (if h = bea then _ else r.book.seenBea) = (if h = bea then _ else r'.book.seenBea)
    rw [if_neg hh, if_neg hh, hb]
  · show (if ada = ada then max r.book.seenAda r.credits else r.book.seenAda) = _
    rw [if_pos rfl]
  · show (if bea = bea then max r.book.seenBea r.credits else r.book.seenBea) = _
    rw [if_pos rfl]

/-- **One history under the lane rule, for the rule of records of the law.**  The theorem of one
history (`Network.history_eq`) applied to the rule of labels, pages, reader counts, offers and
acknowledgements: every two schedules of the lane rule give the same bank after every half-service,
with the same journals and the same pages with their writers and stamps at every register. -/
theorem history_eq_rule (N : Network V) (ada bea : V) (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V (Book V L) (Payload V L) → Bank V (Book V L) (Payload V L))
    (lane : V → Bool) (first : Bool)
    {sched₁ sched₂ : ℕ → Bank V (Book V L) (Payload V L) → List V × List V}
    (h₁ : LaneSchedule lane first sched₁) (h₂ : LaneSchedule lane first sched₂)
    (b₀ : Bank V (Book V L) (Payload V L)) (n : ℕ) :
    N.history (rule N ada bea) prio prep sched₁ b₀ n
      = N.history (rule N ada bea) prio prep sched₂ b₀ n :=
  N.history_eq (rule N ada bea) prio prep lane first h₁ h₂ b₀ n

/-! ## Two legal orders outside the lane rule: the registers `X`, `Y`, `Z` -/

/-- The three registers of the example. -/
inductive Trio
  | x
  | y
  | z
  deriving DecidableEq

/-- The network of the example: side `0` of `X` leads to `Y`, side `0` of `Y` leads to `Z`, and
every other side leads to a collector. -/
def trioNet : Network Trio where
  near h k := if h = .x ∧ k = 0 then some .y else if h = .y ∧ k = 0 then some .z else none

/-- The opening of the example: `X` and `Y` hold two units, `Z` one, every hand shows side `0`,
`X` holds the source label `0`, which `Y` and `Z` lack, and no unit is in flight. -/
def trioBank : Bank Trio (Book Trio ℕ) (Payload Trio ℕ) where
  regs w :=
    { stock := if w = .z then 1 else 2
      hand := 0
      sent := fun _ => 0
      credits := 0
      book := ⟨if w = .x then {0} else ∅, [], 0, 0, [], []⟩
      journal := [] }
  mail _ _ := none
  collected := 0

/-- The rule of records of the example, with the readers Ada at `X` and Bea at `Y`. -/
def trioRule : Records Trio (Book Trio ℕ) (Payload Trio ℕ) := rule trioNet .x .y

/-- The labels that the credit lines of a journal carry, in order. -/
def creditLabels {V L : Type*} : List (Line V (Payload V L)) → List (Finset L)
  | [] => []
  | .credit _ _ _ p :: t => p.labels :: creditLabels t
  | .debit _ _ _ :: t => creditLabels t

/-- In the order `X`, `Y` the credit line of `Z` carries the label of `X`. -/
theorem trio_xy_labels :
    creditLabels ((trioNet.runNow trioRule trioBank [.x, .y]).regs .z).journal = [{0}] := by
  decide

/-- In the order `Y`, `X` the credit line of `Z` carries no label. -/
theorem trio_yx_labels :
    creditLabels ((trioNet.runNow trioRule trioBank [.y, .x]).regs .z).journal = [∅] := by
  decide

/-- **Competing orders give different journals (the registers `X`, `Y`, `Z`).**  `X` and `Y` hold
two units each, the hand of `X` shows `Y`, the hand of `Y` shows `Z`, and `X` holds a label that `Y`
lacks.  Both orders of the payments of `X` and `Y` are legal, and they end with the same stocks,
hands, payment counts through every side and units collected, and with the same credit counts.  If
`X` pays first, `Y` hands the label on to `Z`; if `Y` pays first, `Z` receives its unit without it.
So the journal of `Z` differs between the two orders. -/
theorem trio_two_orders :
    trioNet.Legal trioBank.counts [.x, .y] ∧ trioNet.Legal trioBank.counts [.y, .x]
      ∧ (trioNet.runNow trioRule trioBank [.x, .y]).counts
        = (trioNet.runNow trioRule trioBank [.y, .x]).counts
      ∧ (∀ w, ((trioNet.runNow trioRule trioBank [.x, .y]).regs w).credits
        = ((trioNet.runNow trioRule trioBank [.y, .x]).regs w).credits)
      ∧ creditLabels ((trioNet.runNow trioRule trioBank [.x, .y]).regs .z).journal = [{0}]
      ∧ creditLabels ((trioNet.runNow trioRule trioBank [.y, .x]).regs .z).journal = [∅]
      ∧ ((trioNet.runNow trioRule trioBank [.x, .y]).regs .z).journal
        ≠ ((trioNet.runNow trioRule trioBank [.y, .x]).regs .z).journal := by
  refine ⟨⟨by decide, by decide, trivial⟩, ⟨by decide, by decide, trivial⟩, ?_, ?_,
    trio_xy_labels, trio_yx_labels, ?_⟩
  · rw [Network.counts_runNow, Network.counts_runNow]
    refine State.ext ?_ ?_ ?_ ?_
    · funext w
      cases w <;> decide
    · funext w
      cases w <;> decide
    · funext w k
      cases w <;> fin_cases k <;> decide
    · decide
  · intro w
    cases w <;> decide
  · intro h
    have e := congrArg creditLabels h
    rw [trio_xy_labels, trio_yx_labels] at e
    exact absurd e (by decide)

/-- **Competing orders settle with the same counts and different records.**  Continued until no
register holds two units (`Y` pays once more through its next side, and `Z` pays its surplus), both
orders are complete legal sequences, they end with the same stocks, hands, payment counts and units
collected, and `Z` ends holding the label of `X` in the first order and no label in the second. -/
theorem trio_settled_orders :
    trioNet.Complete trioBank.counts [.x, .y, .y, .z]
      ∧ trioNet.Complete trioBank.counts [.y, .x, .y, .z]
      ∧ (trioNet.runNow trioRule trioBank [.x, .y, .y, .z]).counts
        = (trioNet.runNow trioRule trioBank [.y, .x, .y, .z]).counts
      ∧ ((trioNet.runNow trioRule trioBank [.x, .y, .y, .z]).regs .z).book.labels = {0}
      ∧ ((trioNet.runNow trioRule trioBank [.y, .x, .y, .z]).regs .z).book.labels = ∅ := by
  have c₁ : trioNet.Complete trioBank.counts [.x, .y, .y, .z] := by
    refine ⟨⟨by decide, by decide, by decide, by decide, trivial⟩, ?_⟩
    intro w
    cases w <;> decide
  have c₂ : trioNet.Complete trioBank.counts [.y, .x, .y, .z] := by
    refine ⟨⟨by decide, by decide, by decide, by decide, trivial⟩, ?_⟩
    intro w
    cases w <;> decide
  exact ⟨c₁, c₂, trioNet.counts_eq_of_complete trioRule c₁ c₂, by decide, by decide⟩

end Labels

end OPH.PayRule

assert_no_sorry OPH.PayRule.Network.counts_payNow
assert_no_sorry OPH.PayRule.Network.counts_eq_of_complete
assert_no_sorry OPH.PayRule.Labels.pages_credit
assert_no_sorry OPH.PayRule.Labels.acks_credit
assert_no_sorry OPH.PayRule.Labels.credit_book_congr
assert_no_sorry OPH.PayRule.Labels.carry_congr
assert_no_sorry OPH.PayRule.Labels.trio_two_orders
assert_no_sorry OPH.PayRule.Labels.trio_settled_orders

#print axioms OPH.PayRule.Network.counts_payNow
#print axioms OPH.PayRule.Network.counts_runNow
#print axioms OPH.PayRule.Network.counts_eq_of_complete
#print axioms OPH.PayRule.Labels.pages_credit
#print axioms OPH.PayRule.Labels.acks_credit
#print axioms OPH.PayRule.Labels.debit_book
#print axioms OPH.PayRule.Labels.credit_book_congr
#print axioms OPH.PayRule.Labels.carry_congr
#print axioms OPH.PayRule.Labels.history_eq_rule
#print axioms OPH.PayRule.Labels.trio_two_orders
#print axioms OPH.PayRule.Labels.trio_settled_orders
