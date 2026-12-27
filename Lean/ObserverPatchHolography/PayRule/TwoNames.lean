import ObserverPatchHolography.PayRule.Service
import ObserverPatchHolography.PayRule.Contacts

/-!
# The repair law: the two names of a contact agree

WHAT IS READ.  The journals and the counts of payments of the registers after a number of
half-services of the lane rule.  The payer names a contact by its side `k` and the ordinal of the
payment on that side; its debit lines through `k` carry the ordinals `1, 2, …` in order
(`ordinals`, `Network.counted_history`).  The receiver `v` behind the gateway `(u, k)` reads its
credit lines for payments of `u` through `k` in the order of its journal (`arrivalOrdinals`): the
`i`-th of them is its `i`-th arrival through that gateway.

WHAT IS ASSUMED.  Finitely many registers, the lane rule (`Network.LaneRule`: every working link
joins two registers of different lanes, and the priority list of every receiver names every gateway
that leads to it once) and a schedule of the lane rule (`LaneSchedule`).  At the start the journals
are empty, no
payment is counted and no unit is in flight.  The preparation keeps every journal and every count
of payments and puts no unit in flight.

WHAT IS PROVED.
* `Network.paired_history`: after every half-service, for every gateway `(u, k)` that leads to a
  working register `v`, the credit lines of `v` for payments of `u` through `k` carry the ordinals
  `1, 2, …` up to the number of payments of `u` through `k`, in this order.  One step of the
  proof: a visit makes at most three payments, one through each side, and a receipt takes every
  unit that waits behind a gateway of its list (`Network.paired_iterate`,
  `Network.paired_receive`).
* `Network.two_names_agree` (the paragraph before Theorem "One causal order"): the list of the
  receiver's arrivals through the gateway and the list of the payer's debits through the side are
  one list, `1, 2, …` up to the count of the payer.  The `i`-th credit through the gateway is the
  credit of the `i`-th debit through the side, so each end finds the contact from its own counts.

The network of `Lanes` names the register behind a side and not the side at which the link
arrives, so the receiver's count is read per gateway.  A half-service and a place in a journal are
work indices.  They are no time of any observer.
-/

namespace OPH.PayRule

variable {V B P : Type*} [DecidableEq V]

/-- The ordinal of a credit line for a payment of `u` through side `k`, and nothing for every other
line. -/
def Line.creditOn (u : V) (k : Fin 3) : Line V P → Option ℕ
  | Line.debit _ _ _ => none
  | Line.credit u' k' n _ => if u' = u ∧ k' = k then some n else none

/-- The ordinals of the credit lines for payments of `u` through side `k`, in the order of the
journal: the receiver's arrivals through the gateway `(u, k)`. -/
def arrivalOrdinals (u : V) (k : Fin 3) (l : List (Line V P)) : List ℕ :=
  l.filterMap (Line.creditOn u k)

/-- The arrivals of two parts of a journal, one after the other. -/
theorem arrivalOrdinals_append (u : V) (k : Fin 3) (l l' : List (Line V P)) :
    arrivalOrdinals u k (l ++ l') = arrivalOrdinals u k l ++ arrivalOrdinals u k l' :=
  List.filterMap_append

/-- A debit line adds no arrival. -/
theorem arrivalOrdinals_debit (u : V) (k : Fin 3) (l : List (Line V P)) (k' : Fin 3) (n : ℕ)
    (p : P) : arrivalOrdinals u k (l ++ [Line.debit k' n p]) = arrivalOrdinals u k l := by
  rw [arrivalOrdinals_append]
  exact List.append_nil _

omit [DecidableEq V] in
/-- If a map sends every entry but `g₀` to nothing, it sends a list that names every entry at most
once to the value at `g₀` when the list names `g₀`, and to nothing otherwise. -/
theorem filterMap_eq_of_unique {γ δ : Type*} [DecidableEq γ] (F : γ → Option δ) (g₀ : γ)
    (hF : ∀ g, g ≠ g₀ → F g = none) :
    ∀ l : List γ, l.Nodup → l.filterMap F = if g₀ ∈ l then (F g₀).toList else [] := by
  intro l
  induction l with
  | nil => intro _; simp
  | cons g l ih =>
    intro hnd
    obtain ⟨hg, hnd'⟩ := List.nodup_cons.1 hnd
    by_cases e : g = g₀
    · rw [e] at hg ⊢
      have hl : l.filterMap F = [] := by rw [ih hnd', if_neg hg]
      rw [if_pos List.mem_cons_self]
      cases hF0 : F g₀ with
      | none =>
        rw [List.filterMap_cons_none hF0]
        exact hl
      | some c =>
        rw [List.filterMap_cons_some hF0]
        exact congrArg (c :: ·) hl
    · rw [List.filterMap_cons_none (hF g e), ih hnd']
      have hiff : g₀ ∈ g :: l ↔ g₀ ∈ l := by
        rw [List.mem_cons]
        exact ⟨fun h => h.resolve_left (fun h' => e h'.symm), Or.inr⟩
      by_cases h₀ : g₀ ∈ l
      · rw [if_pos h₀, if_pos (hiff.2 h₀)]
      · rw [if_neg h₀, if_neg (fun h => h₀ (hiff.1 h))]

namespace Network

variable (N : Network V) (Q : Records V B P) (prio : V → List (V × Fin 3))

/-- **Paired counts.**  For every gateway `(u, k)` that leads to a working register `v`, the
ordinals of the credit lines of `v` for payments of `u` through `k`, followed by the ordinal of the
unit that waits in the slot, are `1, 2, …` up to the number of payments of `u` through `k`. -/
def Paired (b : Bank V B P) : Prop :=
  ∀ u k v, N.near u k = some v →
    arrivalOrdinals u k (b.regs v).journal ++ ((b.mail u k).map Prod.fst).toList
      = List.range' 1 ((b.regs u).sent k)

/-- At the start, with empty journals, no counted payment and no unit in flight, the counts are
paired. -/
theorem paired_start {b₀ : Bank V B P} (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0) :
    N.Paired b₀ := by
  intro u k v _
  simp [arrivalOrdinals, hb₀ u k, hb₀J v, hb₀S u k]

/-- A change that keeps every journal and every count, between banks with no unit in flight,
keeps the counts paired. -/
theorem paired_of_prep {b b' : Bank V B P} (hb : N.Paired b) (hm : ∀ u k, b.mail u k = none)
    (hm' : ∀ u k, b'.mail u k = none) (hj : ∀ x, (b'.regs x).journal = (b.regs x).journal)
    (hs : ∀ x, (b'.regs x).sent = (b.regs x).sent) : N.Paired b' := by
  intro u k v huv
  rw [hj v, hs u, hm' u k]
  have h := hb u k v huv
  rw [hm u k] at h
  exact h

/-- **A payment into an empty slot keeps the counts paired.**  The payment raises the count of the
side of the hand by one and puts the unit with this count into the slot. -/
theorem paired_payBank (h : V) {b : Bank V B P} (hb : N.Paired b)
    (hm : b.mail h (b.regs h).hand = none) : N.Paired (N.payBank Q h b) := by
  intro u k v huv
  have hj : arrivalOrdinals u k ((N.payBank Q h b).regs v).journal
      = arrivalOrdinals u k (b.regs v).journal := by
    rw [payBank_regs, Function.update_apply]
    by_cases e : v = h
    · rw [if_pos e, Records.payReg_journal, arrivalOrdinals_debit, e]
    · rw [if_neg e]
  rw [hj]
  by_cases e : u = h ∧ k = (b.regs h).hand
  · obtain ⟨e1, e2⟩ := e
    rw [e1, e2] at huv ⊢
    have hn : N.near h (b.regs h).hand ≠ none := by
      rw [huv]
      exact Option.some_ne_none v
    have hmail : (N.payBank Q h b).mail h (b.regs h).hand
        = some ((b.regs h).sent (b.regs h).hand + 1, Q.carry h (b.regs h).hand (b.regs h)) := by
      rw [payBank_mail, Function.update_self]
      unfold payOut
      rw [if_neg hn, Function.update_self]
    have hsent : ((N.payBank Q h b).regs h).sent (b.regs h).hand
        = (b.regs h).sent (b.regs h).hand + 1 := by
      rw [payBank_regs, Function.update_self, Records.payReg_sent, Function.update_self]
    have h0 := hb h (b.regs h).hand v huv
    rw [hm] at h0
    change arrivalOrdinals h (b.regs h).hand (b.regs v).journal ++ [] = _ at h0
    rw [List.append_nil] at h0
    rw [hmail, hsent]
    change arrivalOrdinals h (b.regs h).hand (b.regs v).journal
      ++ [(b.regs h).sent (b.regs h).hand + 1] = _
    rw [h0, List.range'_concat,
      show 1 + 1 * (b.regs h).sent (b.regs h).hand = (b.regs h).sent (b.regs h).hand + 1 by omega]
  · have hmail : (N.payBank Q h b).mail u k = b.mail u k := N.payBank_mail_of_ne Q b e
    have hsent : ((N.payBank Q h b).regs u).sent k = (b.regs u).sent k := by
      rw [payBank_regs, Function.update_apply]
      by_cases e1 : u = h
      · rw [if_pos e1, Records.payReg_sent, Function.update_of_ne (fun hk => e ⟨e1, hk⟩), e1]
      · rw [if_neg e1]
    rw [hmail, hsent]
    exact hb u k v huv

/-- **A visit keeps the counts paired.**  At most three payments of `h`, with empty slots on the
sides that its hand will show, keep the counts paired: the hand shows a new side at every
payment. -/
theorem paired_iterate (h : V) : ∀ (m : ℕ) (b : Bank V B P), m ≤ 3 →
    (∀ i : Fin 3, i.val < m → b.mail h ((b.regs h).hand + i) = none) →
    N.Paired b → N.Paired ((N.payBank Q h)^[m] b) := by
  have hfin0 : ∀ a : Fin 3, a + 0 = a := by decide
  have hfin1 : ∀ a i : Fin 3, i.val < 2 → a + 1 + i ≠ a := by decide
  have hfin2 : ∀ i : Fin 3, i.val < 2 → (1 + i).val = i.val + 1 := by decide
  have hfin3 : ∀ a i : Fin 3, a + 1 + i = a + (1 + i) := by decide
  intro m
  induction m with
  | zero => exact fun _ _ _ hb => hb
  | succ m ih =>
    intro b h3 hm hb
    have hm0 : b.mail h (b.regs h).hand = none := by
      have h0 := hm 0 (Nat.succ_pos m)
      rwa [hfin0] at h0
    have hreg : (N.payBank Q h b).regs h = Q.payReg h (b.regs h) := by
      rw [payBank_regs, Function.update_apply, if_pos rfl]
    rw [Function.iterate_succ_apply]
    exact ih (N.payBank Q h b) (by omega)
      (by
        intro i hi
        rw [hreg, Records.payReg_hand]
        have hi2 : i.val < 2 := by omega
        have hne : ¬ (h = h ∧ (b.regs h).hand + 1 + i = (b.regs h).hand) :=
          fun hc => hfin1 _ i hi2 hc.2
        rw [N.payBank_mail_of_ne Q b hne, hfin3]
        exact hm (1 + i) (by rw [hfin2 i hi2]; omega))
      (N.paired_payBank Q h hb hm0)

/-- **An issue keeps the counts paired.**  Senders that are named once each and whose slots are
empty keep the counts paired. -/
theorem paired_issueAll : ∀ (l : List V) (b : Bank V B P), l.Nodup →
    (∀ h ∈ l, ∀ k, b.mail h k = none) → N.Paired b → N.Paired (N.issueAll Q l b) := by
  intro l
  induction l with
  | nil => exact fun _ _ _ hb => hb
  | cons h l ih =>
    intro b hnd hm hb
    obtain ⟨hh, hnd'⟩ := List.nodup_cons.1 hnd
    have hne : ∀ g ∈ l, h ≠ g := fun g hg e => hh (by rw [e]; exact hg)
    have hb' : N.Paired (N.issue Q h b) :=
      N.paired_iterate Q h (visits (b.regs h).stock) b (min_le_left _ _)
        (fun _ _ => hm h (List.mem_cons.2 (Or.inl rfl)) _) hb
    exact ih (N.issue Q h b) hnd' (fun g hg k => by
      show ((N.payBank Q h)^[visits (b.regs h).stock] b).mail g k = none
      rw [N.iterate_payBank_mail_of_ne Q (hne g hg)]
      exact hm g (List.mem_cons.2 (Or.inr hg)) k) hb'

/-- The ordinal that receiver `v` credits behind the gateway `g` for a payment of `u` through
`k`. -/
def gateOrdinal (v u : V) (k : Fin 3) (b : Bank V B P) (g : V × Fin 3) : Option ℕ :=
  (N.arrival v b g).bind
    (fun a => Line.creditOn u k (Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2 : Line V P))

/-- The arrivals of a receipt of `v` through the gateway `(u, k)`: the ordinal of the unit in the
slot when the priority list of `v` names the gateway, and nothing otherwise. -/
theorem arrivalOrdinals_arrivals {v : V} (hprio : (prio v).Nodup) {u : V} {k : Fin 3}
    (huv : N.near u k = some v) (b : Bank V B P) :
    arrivalOrdinals u k ((N.arrivals prio v b).map
        (fun a => Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2))
      = if (u, k) ∈ prio v then ((b.mail u k).map Prod.fst).toList else [] := by
  have hfm : arrivalOrdinals u k ((N.arrivals prio v b).map
      (fun a => Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2))
      = (prio v).filterMap (N.gateOrdinal v u k b) := by
    unfold arrivalOrdinals arrivals
    rw [List.filterMap_map, List.filterMap_filterMap]
    rfl
  have hF : ∀ g, g ≠ (u, k) → N.gateOrdinal v u k b g = none := by
    intro g hg
    show (if N.near g.1 g.2 = some v then (b.mail g.1 g.2).map (fun m => (g.1, g.2, m.1, m.2))
      else none).bind
        (fun a => Line.creditOn u k (Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2 : Line V P)) = none
    by_cases hn : N.near g.1 g.2 = some v
    · rw [if_pos hn]
      cases b.mail g.1 g.2 with
      | none => rfl
      | some m =>
        show Line.creditOn u k (Line.credit g.1 g.2 m.1 m.2 : Line V P) = none
        simp only [Line.creditOn]
        exact if_neg (show ¬ (g.1 = u ∧ g.2 = k) from fun hc => hg (Prod.ext hc.1 hc.2))
    · rw [if_neg hn]
      rfl
  have hF0 : N.gateOrdinal v u k b (u, k) = (b.mail u k).map Prod.fst := by
    show (if N.near u k = some v then (b.mail u k).map (fun m => (u, k, m.1, m.2))
      else none).bind
        (fun a => Line.creditOn u k (Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2 : Line V P)) = _
    rw [if_pos huv]
    cases b.mail u k with
    | none => rfl
    | some m =>
      show Line.creditOn u k (Line.credit u k m.1 m.2 : Line V P) = some m.1
      simp [Line.creditOn]
  rw [hfm, filterMap_eq_of_unique _ (u, k) hF (prio v) hprio, hF0]
  exact ite_cond_congr rfl

/-- **A receipt keeps the counts paired.**  When no priority list names a gateway twice, the
receipt of `w` moves the unit behind every gateway of its list from the slot into its journal, in
the order of the list, and changes no other count. -/
theorem paired_receive (hprio : ∀ v, (prio v).Nodup) (w : V) {b : Bank V B P}
    (hb : N.Paired b) : N.Paired (N.receive Q prio w b) := by
  intro u k v huv
  have hsent : ((N.receive Q prio w b).regs u).sent k = (b.regs u).sent k := by
    rw [receive_regs, Function.update_apply]
    by_cases e : u = w
    · rw [if_pos e, e]
      exact congrFun (Records.foldl_creditOwn Q w _ _).2.2 k
    · rw [if_neg e]
  rw [hsent, ← hb u k v huv]
  by_cases e : v = w
  · rw [← e]
    have hj : ((N.receive Q prio v b).regs v).journal
        = (b.regs v).journal ++ (N.arrivals prio v b).map
            (fun a => Line.credit a.1 a.2.1 a.2.2.1 a.2.2.2) := by
      rw [receive_regs, Function.update_self, Records.foldl_creditOwn_journal]
    have hm : (N.receive Q prio v b).mail u k = if (u, k) ∈ prio v then none else b.mail u k := by
      rw [receive_mail]
      by_cases hp : (u, k) ∈ prio v
      · rw [if_pos (show N.near u k = some v ∧ (u, k) ∈ prio v from ⟨huv, hp⟩), if_pos hp]
      · rw [if_neg (show ¬ (N.near u k = some v ∧ (u, k) ∈ prio v) from fun hc => hp hc.2),
          if_neg hp]
    rw [hj, hm, arrivalOrdinals_append, N.arrivalOrdinals_arrivals prio (hprio v) huv b]
    by_cases hp : (u, k) ∈ prio v
    · rw [if_pos hp, if_pos hp]
      simp
    · rw [if_neg hp, if_neg hp, List.append_nil]
  · have hj : ((N.receive Q prio w b).regs v).journal = (b.regs v).journal := by
      rw [receive_regs, Function.update_of_ne e]
    have hm : (N.receive Q prio w b).mail u k = b.mail u k := by
      rw [receive_mail, if_neg (show ¬ (N.near u k = some w ∧ (u, k) ∈ prio w) from
        fun hc => e (Option.some_inj.mp (huv.symm.trans hc.1)))]
    rw [hj, hm]

/-- Receipts keep the counts paired. -/
theorem paired_receiveAll (hprio : ∀ v, (prio v).Nodup) (l : List V) :
    ∀ {b : Bank V B P}, N.Paired b → N.Paired (N.receiveAll Q prio l b) := by
  induction l with
  | nil => exact fun hb => hb
  | cons w l ih => exact fun hb => ih (N.paired_receive Q prio hprio w hb)

variable [Fintype V] (prep : ℕ → Bank V B P → Bank V B P)
  (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P)

/-- **The counts stay paired.**  On finitely many registers, under the lane rule and a schedule of
the lane rule, with empty journals, no counted payment and no unit in flight at the start, and a
preparation that keeps every journal and every count of payments and puts no unit in flight, the
counts are paired after every half-service. -/
theorem paired_history (lane : V → Bool) (first : Bool) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (t : ℕ) :
    N.Paired (N.history Q prio prep sched b₀ t) := by
  have hprep' : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none := by
    intro n b u k h
    cases hc : (prep n b).mail u k with
    | none => rfl
    | some m =>
      rw [hprepM n b u k m hc] at h
      cases h
  have hmail := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep'
  induction t with
  | zero => exact N.paired_start hb₀ hb₀J hb₀S
  | succ t ih =>
    rw [history_succ_issued]
    apply N.paired_receiveAll Q prio hR.nodup
    have hpm : ∀ u k, (prep t (N.history Q prio prep sched b₀ t)).mail u k = none :=
      fun u k => hprep' t _ u k (hmail t u k)
    have hp : N.Paired (prep t (N.history Q prio prep sched b₀ t)) :=
      N.paired_of_prep ih (hmail t) hpm (hprepJ t _) (hprepS t _)
    exact N.paired_issueAll Q (sched t (prep t (N.history Q prio prep sched b₀ t))).1
      (prep t (N.history Q prio prep sched b₀ t))
      (hsched t (prep t (N.history Q prio prep sched b₀ t))).1.1 (fun h _ k => hpm h k) hp

/-- **The two names of a contact agree.**  Under the hypotheses of `paired_history`, after any
number of half-services and for every gateway `(u, k)` that leads to the working register `v`:
the ordinals of the credit lines of `v` for payments of `u` through `k` and the ordinals of the
debit lines of `u` through `k` are one list, `1, 2, …` up to the count of payments of `u` through
`k`.  So the `i`-th arrival through the gateway is the `i`-th payment through the side. -/
theorem two_names_agree (lane : V → Bool) (first : Bool) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hb₀J : ∀ x, (b₀.regs x).journal = []) (hb₀S : ∀ x k, (b₀.regs x).sent k = 0)
    (hprepJ : ∀ n b x, ((prep n b).regs x).journal = (b.regs x).journal)
    (hprepS : ∀ n b x, ((prep n b).regs x).sent = (b.regs x).sent)
    (hprepM : ∀ n b u k m, (prep n b).mail u k = some m → b.mail u k = some m) (T : ℕ)
    {u v : V} {k : Fin 3} (huv : N.near u k = some v) :
    arrivalOrdinals u k ((N.history Q prio prep sched b₀ T).regs v).journal
        = ordinals k ((N.history Q prio prep sched b₀ T).regs u).journal
      ∧ ordinals k ((N.history Q prio prep sched b₀ T).regs u).journal
        = List.range' 1 (((N.history Q prio prep sched b₀ T).regs u).sent k) := by
  have hprep' : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none := by
    intro n b u k h
    cases hc : (prep n b).mail u k with
    | none => rfl
    | some m =>
      rw [hprepM n b u k m hc] at h
      cases h
  have hmail := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep' T u k
  have hpair := N.paired_history Q prio prep sched b₀ lane first hR hsched hb₀ hb₀J hb₀S hprepJ
    hprepS hprepM T u k v huv
  rw [hmail] at hpair
  change arrivalOrdinals u k ((N.history Q prio prep sched b₀ T).regs v).journal ++ [] = _
    at hpair
  rw [List.append_nil] at hpair
  have hcount := N.counted_history Q prio prep sched b₀ hb₀J hb₀S hprepJ hprepS T u k
  exact ⟨hpair.trans hcount.symm, hcount⟩

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.paired_history
#print axioms OPH.PayRule.Network.two_names_agree
