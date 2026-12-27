import ObserverPatchHolography.PayRule.Lanes
import ObserverPatchHolography.PayRule.SharedOrder
import Mathlib.Data.Prod.Lex

/-!
# The repair law: one causal order of the journals

WHAT IS READ.  The journals of the working registers after a number of half-services of the lane
rule (`Network.journalsAt`).  The events are the entries of the journals, each named by its
register and its place in the journal.  The arrows (`Arrow`) run from every entry to the next
entry of the same journal, and from the debit of every contact to its credit: a debit line
`debit k n p` in the journal of `u` and a credit line `credit u k n p'` in the journal of `v` are
matched by the side `k` and the ordinal `n`.

WHAT IS ASSUMED.  At the start the journals are empty, no payment is counted and no unit is in
flight.  The preparation before a half-service writes no journal line, changes no count of
payments and puts no unit in flight: every unit in flight after it was in flight before it, with
the same ordinal and payload.  The priority lists, the schedule and the rule of records are any,
and no lane property of the network enters.

WHAT IS PROVED.
* `writingIndex_lt_of_stages`: let journals be written in phases from empty journals, where every
  phase appends lines and every credit written in a phase has a debit with the same side and
  ordinal in the journal of its payer before that phase.  If the journals name a debit through
  one side with one ordinal at most once, the writing index of an entry (its phase, then its place
  in the journal) rises along every arrow.
* `Network.writingIndex_lt`: the service writes in such phases, the issue and the receipt of every
  half-service being one phase each.  Every unit in flight has its debit line in the journal of
  its payer (`Network.mailRecorded_history`), and the debit lines through a side carry the
  ordinals `1, 2, …` in order (`Network.counted_history`).
* `Network.causal_order_history` (Theorem "One causal order" on the repair law): no chain of
  arrows returns to its start, the chains of arrows together with equality form a partial order,
  and the chains of arrows lie in every transitive relation that contains the arrows.
* `Network.journal_order_history`, `Network.clock_fits_history`: an entry precedes another entry
  of the same journal exactly when it lies at an earlier place of that journal, so every strictly
  increasing assignment of times to the places of one journal rises along the order.

A phase and a writing index are work indices of the computation.  They are no time of any
observer.
-/

namespace OPH.PayRule

open Relation

/-! ## Arrows and writing indices -/

section Arrows

variable {V P : Type*}

/-- The arrows between the entries of the journals `jr`, an entry being named by its register and
its place in the journal: from every entry to the next entry of the same journal, and from the
debit of every contact to its credit, matched by side and ordinal. -/
inductive Arrow (jr : V → List (Line V P)) : V × ℕ → V × ℕ → Prop
  /-- From an entry to the next entry of the same journal. -/
  | next {x : V} {i : ℕ} (h : i + 1 < (jr x).length) : Arrow jr (x, i) (x, i + 1)
  /-- From the debit of a contact in the journal of `u` to its credit in the journal of `v`. -/
  | contact {u v : V} {i j : ℕ} {k : Fin 3} {n : ℕ} {p p' : P}
      (hd : (jr u)[i]? = some (Line.debit k n p))
      (hc : (jr v)[j]? = some (Line.credit u k n p')) : Arrow jr (u, i) (v, j)

/-- Two entries of one journal, the first at an earlier place, are joined by a chain of arrows. -/
theorem chain_of_lt_place (jr : V → List (Line V P)) (x : V) {i : ℕ} :
    ∀ j, i < j → j < (jr x).length → TransGen (Arrow jr) (x, i) (x, j) := by
  intro j hij hj
  induction j with
  | zero => omega
  | succ j ih =>
    rcases (show i < j ∨ i = j by omega) with h | h
    · exact TransGen.tail (ih h (by omega)) (Arrow.next hj)
    · subst h
      exact TransGen.single (Arrow.next hj)

/-- A place within a prefix holds the same entry in the longer list. -/
theorem getElem?_eq_of_prefix {α : Type*} {l₁ l₂ : List α} (h : l₁ <+: l₂) {i : ℕ}
    (hi : i < l₁.length) : l₂[i]? = l₁[i]? := by
  obtain ⟨t, rfl⟩ := h
  exact List.getElem?_append_left hi

section Stages

variable (J : ℕ → V → List (Line V P))

/-- The phase of the place `i` of the journal of `x` among `S` phases of writing: the number of
phases after which the journal of `x` has at most `i` entries. -/
def phaseOf (S : ℕ) (x : V) (i : ℕ) : ℕ :=
  ((Finset.range S).filter (fun s => (J (s + 1) x).length ≤ i)).card

/-- The writing index of an entry: its phase, then its place in the journal, in the dictionary
order. -/
def writingIndex (S : ℕ) (e : V × ℕ) : ℕ ×ₗ ℕ := toLex (phaseOf J S e.1 e.2, e.2)

variable {J}

/-- A later place of a journal has a phase at least as large. -/
theorem phaseOf_mono (S : ℕ) (x : V) {i i' : ℕ} (h : i ≤ i') :
    phaseOf J S x i ≤ phaseOf J S x i' := by
  unfold phaseOf
  apply Finset.card_le_card
  intro s hs
  rw [Finset.mem_filter] at hs ⊢
  exact ⟨hs.1, le_trans hs.2 h⟩

/-- When every phase appends lines, the journal after `a` phases begins the journal after any
`b ≥ a` phases. -/
theorem stages_prefix_of_le (hpre : ∀ s x, J s x <+: J (s + 1) x) (x : V) {a b : ℕ}
    (h : a ≤ b) : J a x <+: J b x := by
  induction h with
  | refl => exact List.prefix_refl _
  | step _ ih => exact ih.trans (hpre _ x)

/-- An entry that the journal holds after `s` phases has a phase of at most `s - 1`. -/
theorem phaseOf_le_pred (hpre : ∀ s x, J s x <+: J (s + 1) x) (S : ℕ) (x : V) {s i : ℕ}
    (hi : i < (J s x).length) : phaseOf J S x i ≤ s - 1 := by
  have hsub : (Finset.range S).filter (fun s' => (J (s' + 1) x).length ≤ i)
      ⊆ Finset.range (s - 1) := by
    intro s' hs'
    rw [Finset.mem_filter] at hs'
    obtain ⟨-, hs2⟩ := hs'
    rw [Finset.mem_range]
    by_contra hc
    have hle := (stages_prefix_of_le hpre x (show s ≤ s' + 1 by omega)).length_le
    omega
  have hcard := Finset.card_le_card hsub
  rw [Finset.card_range] at hcard
  exact hcard

/-- An entry at a place that the journal reaches only after `s ≤ S` phases has a phase of at
least `s`. -/
theorem le_phaseOf (hpre : ∀ s x, J s x <+: J (s + 1) x) {S s : ℕ} (hs : s ≤ S) (x : V)
    {j : ℕ} (hj : (J s x).length ≤ j) : s ≤ phaseOf J S x j := by
  have hsub : Finset.range s
      ⊆ (Finset.range S).filter (fun s' => (J (s' + 1) x).length ≤ j) := by
    intro s' hs'
    rw [Finset.mem_range] at hs'
    rw [Finset.mem_filter, Finset.mem_range]
    refine ⟨by omega, ?_⟩
    have hle := (stages_prefix_of_le hpre x (show s' + 1 ≤ s by omega)).length_le
    omega
  have hcard := Finset.card_le_card hsub
  rw [Finset.card_range] at hcard
  exact hcard

/-- A place between the lengths of a journal before and after `S` phases is reached in one of
these phases. -/
theorem exists_phase (f : ℕ → ℕ) (j : ℕ) :
    ∀ S, f 0 ≤ j → j < f S → ∃ s, s < S ∧ f s ≤ j ∧ j < f (s + 1) := by
  intro S
  induction S with
  | zero => intro h0 h1; omega
  | succ S ih =>
    intro h0 h1
    by_cases h : j < f S
    · obtain ⟨s, hs, h2, h3⟩ := ih h0 h
      exact ⟨s, by omega, h2, h3⟩
    · exact ⟨S, by omega, by omega, h1⟩

/-- **The writing index rises along every arrow.**  Let journals be written in phases from empty
journals, where every phase appends lines and every credit written in a phase has a debit with the
same side and ordinal in the journal of its payer before that phase.  If the journals after `S`
phases name a debit through one side with one ordinal at most once, the writing index rises along
every arrow between their entries. -/
theorem writingIndex_lt_of_stages (hJ0 : ∀ x, J 0 x = []) (hpre : ∀ s x, J s x <+: J (s + 1) x)
    (hcredit : ∀ (s : ℕ) (v : V) (j : ℕ) (u : V) (k : Fin 3) (n : ℕ) (p : P),
      (J s v).length ≤ j → (J (s + 1) v)[j]? = some (Line.credit u k n p) →
        ∃ p' : P, Line.debit k n p' ∈ J s u)
    (S : ℕ)
    (huniq : ∀ (x : V) (k : Fin 3) (n i i' : ℕ) (p p' : P),
      (J S x)[i]? = some (Line.debit k n p) → (J S x)[i']? = some (Line.debit k n p') → i = i')
    {a b : V × ℕ} (h : Arrow (J S) a b) : writingIndex J S a < writingIndex J S b := by
  cases h with
  | @next x i _ =>
    show toLex (phaseOf J S x i, i) < toLex (phaseOf J S x (i + 1), i + 1)
    rcases (phaseOf_mono S x (Nat.le_succ i)).lt_or_eq with h | h
    · exact Prod.Lex.toLex_lt_toLex.2 (Or.inl h)
    · exact Prod.Lex.toLex_lt_toLex.2 (Or.inr ⟨h, Nat.lt_succ_self i⟩)
  | @contact u v i j k n p p' hd hc =>
    show toLex (phaseOf J S u i, i) < toLex (phaseOf J S v j, j)
    obtain ⟨hjS, -⟩ := List.getElem?_eq_some_iff.1 hc
    obtain ⟨s, hsS, hs1, hs2⟩ :=
      exists_phase (fun s => (J s v).length) j S (by simp [hJ0]) hjS
    have hc' : (J (s + 1) v)[j]? = some (Line.credit u k n p') := by
      rw [← getElem?_eq_of_prefix (stages_prefix_of_le hpre v (show s + 1 ≤ S by omega)) hs2]
      exact hc
    obtain ⟨p'', hmem⟩ := hcredit s v j u k n p' hs1 hc'
    obtain ⟨i₀, hi₀⟩ := List.mem_iff_getElem?.1 hmem
    obtain ⟨hlt, -⟩ := List.getElem?_eq_some_iff.1 hi₀
    have hi₀S : (J S u)[i₀]? = some (Line.debit k n p'') := by
      rw [getElem?_eq_of_prefix (stages_prefix_of_le hpre u (show s ≤ S by omega)) hlt]
      exact hi₀
    have heq : i₀ = i := huniq u k n i₀ i p'' p hi₀S hd
    have h1 := phaseOf_le_pred hpre S u hlt
    have h2 := le_phaseOf hpre (show s ≤ S by omega) v hs1
    have h3 : 1 ≤ s := by
      rcases Nat.eq_zero_or_pos s with h0 | h0
      · rw [h0, hJ0] at hlt
        simp at hlt
      · exact h0
    rw [heq] at h1
    have h4 : phaseOf J S u i < phaseOf J S v j := by omega
    exact Prod.Lex.toLex_lt_toLex.2 (Or.inl h4)

/-- Of two entries of one journal, the entry with the smaller writing index lies at the earlier
place. -/
theorem lt_of_writingIndex_lt (S : ℕ) (x : V) {i j : ℕ}
    (h : writingIndex J S (x, i) < writingIndex J S (x, j)) : i < j := by
  have h' : phaseOf J S x i < phaseOf J S x j ∨ phaseOf J S x i = phaseOf J S x j ∧ i < j :=
    Prod.Lex.toLex_lt_toLex.1 h
  by_contra hji
  have hmono := phaseOf_mono (J := J) S x (show j ≤ i by omega)
  omega

end Stages

end Arrows

/-! ## Debit ordinals, appended lines and recorded units -/

section Lines

variable {V B P : Type*}

/-- The ordinal of a debit line through side `k`, and nothing for every other line. -/
def Line.debitOn (k : Fin 3) : Line V P → Option ℕ
  | Line.debit k' n _ => if k' = k then some n else none
  | Line.credit _ _ _ _ => none

/-- The ordinals of the debit lines through side `k`, in the order of the journal. -/
def ordinals (k : Fin 3) (l : List (Line V P)) : List ℕ := l.filterMap (Line.debitOn k)

/-- The debit lines of a register through every side carry the ordinals `1, 2, …` up to its count
of payments through that side, in this order. -/
def Reg.Counted (r : Reg V B P) : Prop := ∀ k, ordinals k r.journal = List.range' 1 (r.sent k)

/-- Two places of a list whose entries the map `f` sends to one value are one place, when the
values of `f` along the list are all different. -/
theorem eq_of_nodup_filterMap {α β : Type*} (f : α → Option β) :
    ∀ (l : List α), (l.filterMap f).Nodup → ∀ {i i' : ℕ} {a a' : α} {b : β},
      l[i]? = some a → l[i']? = some a' → f a = some b → f a' = some b → i = i' := by
  intro l
  induction l with
  | nil =>
    intro _ i i' a a' b hi
    simp at hi
  | cons x l ih =>
    intro hnd i i' a a' b hi hi' ha ha'
    have htail : (l.filterMap f).Nodup := by
      cases hx : f x with
      | none => rwa [List.filterMap_cons_none hx] at hnd
      | some c =>
        rw [List.filterMap_cons_some hx] at hnd
        exact (List.nodup_cons.1 hnd).2
    have hnot : ∀ {j : ℕ} {a'' : α}, f x = some b → l[j]? = some a'' → f a'' = some b → False := by
      intro j a'' hx hj hb
      rw [List.filterMap_cons_some hx] at hnd
      exact (List.nodup_cons.1 hnd).1 (List.mem_filterMap.2 ⟨a'', List.mem_of_getElem? hj, hb⟩)
    cases i with
    | zero =>
      cases i' with
      | zero => rfl
      | succ i' =>
        have hxa : x = a := by simpa using hi
        rw [List.getElem?_cons_succ] at hi'
        exact (hnot (by rw [hxa]; exact ha) hi' ha').elim
    | succ i =>
      cases i' with
      | zero =>
        have hxa : x = a' := by simpa using hi'
        rw [List.getElem?_cons_succ] at hi
        exact (hnot (by rw [hxa]; exact ha') hi ha).elim
      | succ i' =>
        rw [List.getElem?_cons_succ] at hi hi'
        rw [ih htail hi hi' ha ha']

/-- **One debit per side and ordinal.**  A register whose debit lines are counted names a debit
through one side with one ordinal at most once. -/
theorem Reg.Counted.unique {r : Reg V B P} (hr : r.Counted) {k : Fin 3} {n i i' : ℕ} {p p' : P}
    (hi : r.journal[i]? = some (Line.debit k n p))
    (hi' : r.journal[i']? = some (Line.debit k n p')) : i = i' := by
  have hnd : (r.journal.filterMap (Line.debitOn k)).Nodup := by
    have hk := hr k
    unfold ordinals at hk
    rw [hk]
    exact List.nodup_range'
  exact eq_of_nodup_filterMap (Line.debitOn k) r.journal hnd (b := n) hi hi'
    (by simp [Line.debitOn]) (by simp [Line.debitOn])

/-- The journal after a credit for the arrival `a`. -/
theorem Records.creditOwn_journal (Q : Records V B P) (v : V) (r : Reg V B P)
    (a : V × Fin 3 × ℕ × P) :
    (Q.creditOwn v r a).journal = r.journal ++ [Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2] := rfl

/-- The journal after a payment. -/
theorem Records.payReg_journal (Q : Records V B P) (h : V) (r : Reg V B P) :
    (Q.payReg h r).journal
      = r.journal ++ [Line.debit r.hand (r.sent r.hand + 1) (Q.carry h r.hand r)] := rfl

/-- Credits for the arrivals `l` append one credit line for each arrival, in their order. -/
theorem Records.foldl_creditOwn_journal (Q : Records V B P) (v : V) :
    ∀ (l : List (V × Fin 3 × ℕ × P)) (r : Reg V B P),
      (l.foldl (Q.creditOwn v) r).journal
        = r.journal ++ l.map (fun a => Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2) := by
  intro l
  induction l with
  | nil => intro r; simp
  | cons a l ih =>
    intro r
    rw [List.foldl_cons, ih, Records.creditOwn_journal, List.map_cons, List.append_assoc,
      List.singleton_append]

namespace Network

/-- Payments and credits keep the debit lines of a register counted. -/
theorem counted_respects (Q : Records V B P) :
    Respects Q (fun r r' : Reg V B P => r.Counted → r'.Counted) where
  refl _ := fun h => h
  trans h₁ h₂ := fun h => h₂ (h₁ h)
  pay h r := by
    intro hr k
    have hk := hr k
    show ordinals k (r.journal ++ [Line.debit r.hand (r.sent r.hand + 1) (Q.carry h r.hand r)])
      = List.range' 1 (Function.update r.sent r.hand (r.sent r.hand + 1) k)
    unfold ordinals at hk ⊢
    rw [List.filterMap_append, hk]
    by_cases e : r.hand = k
    · subst e
      have hd : Line.debitOn r.hand
          (Line.debit r.hand (r.sent r.hand + 1) (Q.carry h r.hand r) : Line V P)
          = some (r.sent r.hand + 1) := by simp [Line.debitOn]
      rw [List.filterMap_cons_some hd, List.filterMap_nil, Function.update_self,
        List.range'_concat, show 1 + 1 * r.sent r.hand = r.sent r.hand + 1 by omega]
    · have hd : Line.debitOn k
          (Line.debit r.hand (r.sent r.hand + 1) (Q.carry h r.hand r) : Line V P) = none := by
        simp [Line.debitOn, e]
      rw [List.filterMap_cons_none hd, List.filterMap_nil, List.append_nil,
        Function.update_of_ne (Ne.symm e)]
  credit v r a := by
    intro hr k
    have hk := hr k
    show ordinals k (r.journal ++ [Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2])
      = List.range' 1 (r.sent k)
    unfold ordinals at hk ⊢
    rw [List.filterMap_append, hk]
    simp [Line.debitOn]

end Network

/-- The journal `l'` is the journal `l` followed by lines with the property `q`. -/
def AppendsWith (q : Line V P → Prop) (l l' : List (Line V P)) : Prop :=
  ∃ m, l' = l ++ m ∧ ∀ y ∈ m, q y

/-- Every journal follows itself with no appended line. -/
theorem AppendsWith.refl (q : Line V P → Prop) (l : List (Line V P)) : AppendsWith q l l :=
  ⟨[], (List.append_nil l).symm, fun _ h => by simp at h⟩

/-- Lines appended in two steps are appended in one. -/
theorem AppendsWith.trans {q : Line V P → Prop} {l l' l'' : List (Line V P)}
    (h₁ : AppendsWith q l l') (h₂ : AppendsWith q l' l'') : AppendsWith q l l'' := by
  obtain ⟨m, rfl, hm⟩ := h₁
  obtain ⟨m', rfl, hm'⟩ := h₂
  exact ⟨m ++ m', List.append_assoc _ _ _,
    fun y hy => (List.mem_append.1 hy).elim (hm y) (hm' y)⟩

/-- A journal with appended lines begins with the journal before. -/
theorem AppendsWith.isPrefix {q : Line V P → Prop} {l l' : List (Line V P)}
    (h : AppendsWith q l l') : l <+: l' := by
  obtain ⟨m, rfl, -⟩ := h
  exact List.prefix_append _ _

/-- A line at a place beyond the length of the journal before has the property `q`. -/
theorem AppendsWith.new {q : Line V P → Prop} {l l' : List (Line V P)} (h : AppendsWith q l l')
    {j : ℕ} {y : Line V P} (hj : l.length ≤ j) (hy : l'[j]? = some y) : q y := by
  obtain ⟨m, rfl, hm⟩ := h
  rw [List.getElem?_append_right hj] at hy
  exact hm y (List.mem_of_getElem? hy)

/-- A debit line. -/
def Line.IsDebit (y : Line V P) : Prop := ∃ k n p, y = Line.debit k n p

/-- A credit line for a unit that waits in the bank `c`: the line names the payer and its side,
and the unit in the slot of that side has the ordinal and the payload of the line. -/
def Line.FromMail (c : Bank V B P) (y : Line V P) : Prop :=
  ∃ u k n p, y = Line.credit u k n p ∧ c.mail u k = some (n, p)

/-- Every unit in flight has its debit line, with the same side, ordinal and payload, in the
journal of its payer. -/
def Bank.MailRecorded (b : Bank V B P) : Prop :=
  ∀ u k n p, b.mail u k = some (n, p) → Line.debit k n p ∈ (b.regs u).journal

/-- A change that keeps every journal and puts no unit in flight keeps every unit in flight
recorded. -/
theorem Bank.MailRecorded.of_eq {b b' : Bank V B P} (hb : b.MailRecorded)
    (hm : ∀ u k m, b'.mail u k = some m → b.mail u k = some m)
    (hj : ∀ x, (b'.regs x).journal = (b.regs x).journal) : b'.MailRecorded := by
  intro u k n p h
  rw [hj u]
  exact hb u k n p (hm u k _ h)

/-- A change that appends to the journals and puts no unit in flight keeps every unit in flight
recorded. -/
theorem Bank.MailRecorded.of_prefix {b b' : Bank V B P} (hb : b.MailRecorded)
    (hm : ∀ u k m, b'.mail u k = some m → b.mail u k = some m)
    (hj : ∀ x, (b.regs x).journal <+: (b'.regs x).journal) : b'.MailRecorded :=
  fun u k n p h => (hj u).subset (hb u k n p (hm u k _ h))

end Lines

/-! ## The service writes in phases -/

variable {V B P : Type*} [DecidableEq V]

namespace Network

variable (N : Network V) (Q : Records V B P) (prio : V → List (V × Fin 3))

/-- A payment appends one debit line to the journal of the payer and leaves every other journal
as it is. -/
theorem appendsWith_payBank (h : V) (b : Bank V B P) (x : V) :
    AppendsWith Line.IsDebit (b.regs x).journal ((N.payBank Q h b).regs x).journal := by
  rw [payBank_regs, Function.update_apply]
  split_ifs with e
  · rw [e, Records.payReg_journal]
    exact ⟨_, rfl, fun y hy => ⟨_, _, _, List.mem_singleton.1 hy⟩⟩
  · exact AppendsWith.refl _ _

/-- Payments of one sender append debit lines only. -/
theorem appendsWith_iterate (h : V) (m : ℕ) (b : Bank V B P) (x : V) :
    AppendsWith Line.IsDebit (b.regs x).journal (((N.payBank Q h)^[m] b).regs x).journal := by
  induction m generalizing b with
  | zero => exact AppendsWith.refl _ _
  | succ m ih =>
    rw [Function.iterate_succ_apply]
    exact (N.appendsWith_payBank Q h b x).trans (ih _)

/-- The issues of the senders `l` append debit lines only. -/
theorem appendsWith_issueAll (l : List V) (b : Bank V B P) (x : V) :
    AppendsWith Line.IsDebit (b.regs x).journal ((N.issueAll Q l b).regs x).journal := by
  induction l generalizing b with
  | nil => exact AppendsWith.refl _ _
  | cons h l ih =>
    show AppendsWith Line.IsDebit _ ((N.issueAll Q l (N.issue Q h b)).regs x).journal
    exact (N.appendsWith_iterate Q h (visits (b.regs h).stock) b x).trans (ih (N.issue Q h b))

/-- A receipt puts no unit in flight: a unit in a slot after the receipt was in that slot
before. -/
theorem receive_mail_some (v : V) (b : Bank V B P) {u : V} {k : Fin 3} {m : ℕ × P}
    (h : (N.receive Q prio v b).mail u k = some m) : b.mail u k = some m := by
  rw [receive_mail] at h
  by_cases hc : N.near u k = some v ∧ (u, k) ∈ prio v
  · rw [if_pos hc] at h
    simp at h
  · rwa [if_neg hc] at h

/-- The credits of receiver `v` append credit lines for units that wait in the bank `c₀`, when
every unit in flight before the receipt waits in `c₀`. -/
theorem appendsWith_receive_self (c₀ : Bank V B P) (v : V) (b : Bank V B P)
    (hsub : ∀ u k m, b.mail u k = some m → c₀.mail u k = some m) :
    AppendsWith (Line.FromMail c₀) (b.regs v).journal
      ((N.arrivals prio v b).foldl (Q.creditOwn v) (b.regs v)).journal := by
  refine ⟨_, Records.foldl_creditOwn_journal Q v _ _, ?_⟩
  intro y hy
  obtain ⟨a, ha, rfl⟩ := List.mem_map.1 hy
  have ha' : a ∈ (prio v).filterMap (N.arrival v b) := ha
  obtain ⟨g, -, hg⟩ := List.mem_filterMap.1 ha'
  unfold arrival at hg
  by_cases hn : N.near g.1 g.2 = some v
  · rw [if_pos hn] at hg
    obtain ⟨m, hm, rfl⟩ := Option.map_eq_some_iff.1 hg
    exact ⟨g.1, g.2, m.1, m.2, rfl, hsub _ _ _ hm⟩
  · rw [if_neg hn] at hg
    simp at hg

/-- A receipt appends credit lines for units that wait in the bank `c₀`, when every unit in flight
before the receipt waits in `c₀`. -/
theorem appendsWith_receive (c₀ : Bank V B P) (v : V) (b : Bank V B P)
    (hsub : ∀ u k m, b.mail u k = some m → c₀.mail u k = some m) (x : V) :
    AppendsWith (Line.FromMail c₀) (b.regs x).journal ((N.receive Q prio v b).regs x).journal := by
  rw [receive_regs, Function.update_apply]
  split_ifs with e
  · rw [e]
    exact N.appendsWith_receive_self Q prio c₀ v b hsub
  · exact AppendsWith.refl _ _

/-- The receipts of the receivers `l` append credit lines for units that wait in the bank `c₀`,
when every unit in flight before them waits in `c₀`. -/
theorem appendsWith_receiveAll (c₀ : Bank V B P) (l : List V) :
    ∀ (b : Bank V B P), (∀ u k m, b.mail u k = some m → c₀.mail u k = some m) → ∀ x,
      AppendsWith (Line.FromMail c₀) (b.regs x).journal
        ((N.receiveAll Q prio l b).regs x).journal := by
  induction l with
  | nil => intro b _ x; exact AppendsWith.refl _ _
  | cons v l ih =>
    intro b hsub x
    show AppendsWith _ _ ((N.receiveAll Q prio l (N.receive Q prio v b)).regs x).journal
    exact (N.appendsWith_receive Q prio c₀ v b hsub x).trans
      (ih _ (fun u k m hm => hsub u k m (N.receive_mail_some Q prio v b hm)) x)

/-- A payment keeps every unit in flight recorded: the unit that it puts in flight has the debit
line that it appends. -/
theorem mailRecorded_payBank (h : V) {b : Bank V B P} (hb : b.MailRecorded) :
    (N.payBank Q h b).MailRecorded := by
  intro u k n p hm
  rw [payBank_mail, Function.update_apply] at hm
  rw [payBank_regs, Function.update_apply]
  by_cases e : u = h
  · rw [if_pos e] at hm ⊢
    rw [Records.payReg_journal]
    unfold payOut at hm
    by_cases hn : N.near h (b.regs h).hand = none
    · rw [if_pos hn] at hm
      exact List.mem_append_left _ (hb h k n p hm)
    · rw [if_neg hn, Function.update_apply] at hm
      by_cases hk : k = (b.regs h).hand
      · rw [if_pos hk, Option.some.injEq, Prod.mk.injEq] at hm
        obtain ⟨rfl, rfl⟩ := hm
        rw [hk]
        exact List.mem_append_right _ (List.mem_singleton_self _)
      · rw [if_neg hk] at hm
        exact List.mem_append_left _ (hb h k n p hm)
  · rw [if_neg e] at hm ⊢
    exact hb u k n p hm

/-- Payments of one sender keep every unit in flight recorded. -/
theorem mailRecorded_iterate (h : V) (m : ℕ) :
    ∀ {b : Bank V B P}, b.MailRecorded → ((N.payBank Q h)^[m] b).MailRecorded := by
  induction m with
  | zero => exact fun hb => hb
  | succ m ih =>
    intro b hb
    rw [Function.iterate_succ_apply]
    exact ih (N.mailRecorded_payBank Q h hb)

/-- An issue keeps every unit in flight recorded. -/
theorem mailRecorded_issueAll (l : List V) :
    ∀ {b : Bank V B P}, b.MailRecorded → (N.issueAll Q l b).MailRecorded := by
  induction l with
  | nil => exact fun hb => hb
  | cons h l ih =>
    intro b hb
    exact ih (N.mailRecorded_iterate Q h (visits (b.regs h).stock) hb)

/-- Receipts keep every unit in flight recorded. -/
theorem mailRecorded_receiveAll (l : List V) :
    ∀ {b : Bank V B P}, b.MailRecorded → (N.receiveAll Q prio l b).MailRecorded := by
  induction l with
  | nil => exact fun hb => hb
  | cons v l ih =>
    intro b hb
    exact ih (hb.of_prefix (fun u k m hm => N.receive_mail_some Q prio v b hm)
      (fun x => (N.appendsWith_receive Q prio b v b (fun _ _ _ h => h) x).isPrefix))

variable (prep : ℕ → Bank V B P → Bank V B P) (sched : ℕ → Bank V B P → List V × List V)
  (b₀ : Bank V B P)

/-- The bank after the issue of half-service `t` and before its receipt. -/
def issued (t : ℕ) : Bank V B P :=
  N.issueAll Q (sched t (prep t (N.history Q prio prep sched b₀ t))).1
    (prep t (N.history Q prio prep sched b₀ t))

/-- Half-service `t` ends with the receipt that follows its issue. -/
theorem history_succ_issued (t : ℕ) :
    N.history Q prio prep sched b₀ (t + 1)
      = N.receiveAll Q prio (sched t (prep t (N.history Q prio prep sched b₀ t))).2
          (N.issued Q prio prep sched b₀ t) := by
  rw [history_succ]
  rfl

/-- The journal of register `x` after `s` phases of writing: phase `2 t` is the issue of
half-service `t` and phase `2 t + 1` its receipt. -/
def stageJournal (s : ℕ) (x : V) : List (Line V P) :=
  if s % 2 = 0 then ((N.history Q prio prep sched b₀ (s / 2)).regs x).journal
  else ((N.issued Q prio prep sched b₀ (s / 2)).regs x).journal

/-- The journals of the registers after `T` half-services. -/
def journalsAt (T : ℕ) (x : V) : List (Line V P) :=
  ((N.history Q prio prep sched b₀ T).regs x).journal

/-- After `2 t` phases the journals are those after `t` half-services. -/
theorem stageJournal_even (t : ℕ) (x : V) :
    N.stageJournal Q prio prep sched b₀ (2 * t) x
      = ((N.history Q prio prep sched b₀ t).regs x).journal := by
  rw [stageJournal, if_pos (show 2 * t % 2 = 0 by omega), show 2 * t / 2 = t by omega]

/-- After `2 t + 1` phases the journals are those after the issue of half-service `t`. -/
theorem stageJournal_odd (t : ℕ) (x : V) :
    N.stageJournal Q prio prep sched b₀ (2 * t + 1) x
      = ((N.issued Q prio prep sched b₀ t).regs x).journal := by
  rw [stageJournal, if_neg (show ¬ (2 * t + 1) % 2 = 0 by omega),
    show (2 * t + 1) / 2 = t by omega]

/-- Before the first phase the journals are those at the start. -/
theorem stageJournal_zero (hb₀J : ∀ x, (b₀.regs x).journal = []) (x : V) :
    N.stageJournal Q prio prep sched b₀ 0 x = [] := by
  have h := N.stageJournal_even Q prio prep sched b₀ 0 x
  rw [Nat.mul_zero] at h
  rw [h]
  exact hb₀J x

/-- The issue of half-service `t` appends debit lines only, when the preparation keeps every
journal. -/
theorem appendsWith_issue_phase
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal) (t : ℕ) (x : V) :
    AppendsWith Line.IsDebit (N.stageJournal Q prio prep sched b₀ (2 * t) x)
      (N.stageJournal Q prio prep sched b₀ (2 * t + 1) x) := by
  rw [stageJournal_even, stageJournal_odd, issued,
    ← hprepJ t (N.history Q prio prep sched b₀ t) x]
  exact N.appendsWith_issueAll Q _ _ x

/-- The receipt of half-service `t` appends credit lines for units that wait after its issue. -/
theorem appendsWith_receipt_phase (t : ℕ) (x : V) :
    AppendsWith (Line.FromMail (N.issued Q prio prep sched b₀ t))
      (N.stageJournal Q prio prep sched b₀ (2 * t + 1) x)
      (N.stageJournal Q prio prep sched b₀ (2 * t + 1 + 1) x) := by
  rw [show 2 * t + 1 + 1 = 2 * (t + 1) by omega, stageJournal_odd, stageJournal_even,
    history_succ_issued]
  exact N.appendsWith_receiveAll Q prio (N.issued Q prio prep sched b₀ t) _
    (N.issued Q prio prep sched b₀ t) (fun _ _ _ h => h) x

/-- Every phase appends lines. -/
theorem stageJournal_prefix
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal) (s : ℕ) (x : V) :
    N.stageJournal Q prio prep sched b₀ s x <+: N.stageJournal Q prio prep sched b₀ (s + 1) x := by
  obtain ⟨t, rfl | rfl⟩ : ∃ t, s = 2 * t ∨ s = 2 * t + 1 := ⟨s / 2, by omega⟩
  · exact (N.appendsWith_issue_phase Q prio prep sched b₀ hprepJ t x).isPrefix
  · exact (N.appendsWith_receipt_phase Q prio prep sched b₀ t x).isPrefix

/-- **A credit follows its debit.**  Every credit line written in a phase has a debit line with the
same side, ordinal and payload in the journal of its payer before that phase, when every unit in
flight after an issue is recorded. -/
theorem stageJournal_credit
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hrec : ∀ t, (N.issued Q prio prep sched b₀ t).MailRecorded) (s : ℕ) (v : V) (j : ℕ)
    (u : V) (k : Fin 3) (n : ℕ) (p : P)
    (hj : (N.stageJournal Q prio prep sched b₀ s v).length ≤ j)
    (hc : (N.stageJournal Q prio prep sched b₀ (s + 1) v)[j]? = some (Line.credit u k n p)) :
    ∃ p' : P, Line.debit k n p' ∈ N.stageJournal Q prio prep sched b₀ s u := by
  obtain ⟨t, rfl | rfl⟩ : ∃ t, s = 2 * t ∨ s = 2 * t + 1 := ⟨s / 2, by omega⟩
  · obtain ⟨_, _, _, he⟩ := (N.appendsWith_issue_phase Q prio prep sched b₀ hprepJ t v).new hj hc
    cases he
  · obtain ⟨_, _, _, _, he, hm⟩ :=
      (N.appendsWith_receipt_phase Q prio prep sched b₀ t v).new hj hc
    simp only [Line.credit.injEq] at he
    obtain ⟨h1, h2, h3, h4⟩ := he
    rw [← h1, ← h2, ← h3, ← h4] at hm
    refine ⟨p, ?_⟩
    rw [stageJournal_odd]
    exact hrec t u k n p hm

/-- The issue of half-service `t` keeps every unit in flight recorded, when the preparation keeps
every journal and puts no unit in flight. -/
theorem mailRecorded_issued_of
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) {t : ℕ}
    (h : (N.history Q prio prep sched b₀ t).MailRecorded) :
    (N.issued Q prio prep sched b₀ t).MailRecorded :=
  N.mailRecorded_issueAll Q _ (h.of_eq (hprepM t _) (hprepJ t _))

/-- **Every unit in flight is recorded.**  If no unit is in flight at the start, and the
preparation keeps every journal and puts no unit in flight, every unit in flight after any number
of half-services has its debit line in the journal of its payer. -/
theorem mailRecorded_history (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (t : ℕ) :
    (N.history Q prio prep sched b₀ t).MailRecorded := by
  induction t with
  | zero =>
    intro u k n p h
    have h' : b₀.mail u k = some (n, p) := h
    rw [hb₀ u k] at h'
    cases h'
  | succ t ih =>
    rw [history_succ_issued]
    exact N.mailRecorded_receiveAll Q prio _
      (N.mailRecorded_issued_of Q prio prep sched b₀ hprepJ hprepM ih)

/-- **Debit lines stay counted.**  If the journals at the start are empty, no payment is counted at
the start, and the preparation keeps every journal and every count of payments, the debit lines of
every register through every side carry the ordinals `1, 2, …` after any number of
half-services. -/
theorem counted_history (hb₀J : ∀ x, (b₀.regs x).journal = [])
    (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent) (T : ℕ) (x : V) :
    ((N.history Q prio prep sched b₀ T).regs x).Counted := by
  have h0 : (b₀.regs x).Counted := by
    intro k
    simp [ordinals, hb₀J x, hb₀S x k]
  exact (counted_respects Q).history (N := N) prio prep
    (fun n b y hy k => by rw [hprepJ n b y, hprepS n b y]; exact hy k) sched b₀ T x h0

/-- **The writing index rises along every arrow of the service.**  If at the start the journals
are empty, no payment is counted and no unit is in flight, and the preparation keeps every journal
and every count of payments and puts no unit in flight, the writing index of the phases of the
service rises along every arrow between the entries of the journals after `T` half-services. -/
theorem writingIndex_lt (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ)
    {a b : V × ℕ} (h : Arrow (N.journalsAt Q prio prep sched b₀ T) a b) :
    writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T) a
      < writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T) b := by
  have hJ : N.stageJournal Q prio prep sched b₀ (2 * T) = N.journalsAt Q prio prep sched b₀ T :=
    funext fun x => N.stageJournal_even Q prio prep sched b₀ T x
  have hrec : ∀ t, (N.issued Q prio prep sched b₀ t).MailRecorded := fun t =>
    N.mailRecorded_issued_of Q prio prep sched b₀ hprepJ hprepM
      (N.mailRecorded_history Q prio prep sched b₀ hb₀ hprepJ hprepM t)
  refine writingIndex_lt_of_stages (J := N.stageJournal Q prio prep sched b₀)
    (N.stageJournal_zero Q prio prep sched b₀ hb₀J)
    (N.stageJournal_prefix Q prio prep sched b₀ hprepJ)
    (N.stageJournal_credit Q prio prep sched b₀ hprepJ hrec) (2 * T) ?_ (by rw [hJ]; exact h)
  intro x k n i i' p p' hi hi'
  rw [hJ] at hi hi'
  exact (N.counted_history Q prio prep sched b₀ hb₀J hb₀S hprepJ hprepS T x).unique hi hi'

/-- **One causal order.**  Under the hypotheses of `writingIndex_lt`, after any number of
half-services, in particular on a settled screen: no chain of arrows returns to its start, the
chains of arrows together with equality form a partial order, and the chains of arrows lie in
every transitive relation that contains the arrows. -/
theorem causal_order_history (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ) :
    (∀ e, ¬ TransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) e e)
      ∧ (∀ a b, ReflTransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) a b →
          ReflTransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) b a → a = b)
      ∧ ∀ R : V × ℕ → V × ℕ → Prop, (∀ {a b d : V × ℕ}, R a b → R b d → R a d) →
          (∀ a b, Arrow (N.journalsAt Q prio prep sched b₀ T) a b → R a b) →
          ∀ a b, TransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) a b → R a b := by
  have hw : ∀ a b, Arrow (N.journalsAt Q prio prep sched b₀ T) a b →
      writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T) a
        < writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T) b := fun _ _ h =>
    N.writingIndex_lt Q prio prep sched b₀ hb₀ hb₀J hb₀S hprepJ hprepS hprepM T h
  obtain ⟨h1, -, h3, -⟩ := SharedOrder.causal_order (Arrow (N.journalsAt Q prio prep sched b₀ T))
    (writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T)) hw
  refine ⟨h1, fun a b hab hba => ?_, h3⟩
  rcases reflTransGen_iff_eq_or_transGen.1 hab with e | hab'
  · exact e.symm
  · rcases reflTransGen_iff_eq_or_transGen.1 hba with e | hba'
    · exact e
    · exact absurd (hab'.trans hba') (h1 a)

/-- Under the hypotheses of `writingIndex_lt`, a chain of arrows between two entries of one
journal leads from an earlier place to a later place. -/
theorem lt_of_chain_history (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ) (x : V)
    {i j : ℕ} (h : TransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) (x, i) (x, j)) :
    i < j :=
  lt_of_writingIndex_lt (J := N.stageJournal Q prio prep sched b₀) (2 * T) x
    (SharedOrder.index_lt_of_chain (writingIndex (N.stageJournal Q prio prep sched b₀) (2 * T))
      (fun _ _ h' => N.writingIndex_lt Q prio prep sched b₀ hb₀ hb₀J hb₀S hprepJ hprepS hprepM T
        h') h)

/-- **The order inside one journal is the order of its places.**  Under the hypotheses of
`writingIndex_lt`, an entry precedes another entry of the same journal exactly when it lies at an
earlier place of that journal. -/
theorem journal_order_history (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ) (x : V)
    {i j : ℕ} (hj : j < (N.journalsAt Q prio prep sched b₀ T x).length) :
    TransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) (x, i) (x, j) ↔ i < j :=
  ⟨N.lt_of_chain_history Q prio prep sched b₀ hb₀ hb₀J hb₀S hprepJ hprepS hprepM T x,
    fun hij => chain_of_lt_place _ x j hij hj⟩

/-- **Any clock of one journal fits.**  Under the hypotheses of `writingIndex_lt`, every strictly
increasing assignment of times to the places of one journal rises along every chain of arrows
between two entries of that journal. -/
theorem clock_fits_history (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ) (x : V)
    {α : Type*} [Preorder α] {τ : ℕ → α} (hτ : StrictMono τ) {i j : ℕ}
    (h : TransGen (Arrow (N.journalsAt Q prio prep sched b₀ T)) (x, i) (x, j)) : τ i < τ j :=
  hτ (N.lt_of_chain_history Q prio prep sched b₀ hb₀ hb₀J hb₀S hprepJ hprepS hprepM T x h)

end Network

end OPH.PayRule

#print axioms OPH.PayRule.writingIndex_lt_of_stages
#print axioms OPH.PayRule.Network.writingIndex_lt
#print axioms OPH.PayRule.Network.causal_order_history
#print axioms OPH.PayRule.Network.journal_order_history
#print axioms OPH.PayRule.Network.clock_fits_history
