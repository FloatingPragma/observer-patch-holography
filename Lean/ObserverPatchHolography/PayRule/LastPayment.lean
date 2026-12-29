import ObserverPatchHolography.PayRule.Service

/-!
# The repair law: the last payment crosses no contact between two registers

WHAT IS READ.  The atomic payments of `ObserverPatchHolography.PayRule.Settlement` and the lane
service of `ObserverPatchHolography.PayRule.Service`.  A collector is a gateway `k` of a register
`h` with `near h k = none`.  A shared record here is any record unchanged by a payment to a
collector.  This includes the entries, pages, clock marks and payloads exchanged between working
registers.  The payer's own journal also records the collector debit and does change.

WHAT IS ASSUMED.  Every register holds at least one unit at the opening.  The theorem on the lane
service has the hypotheses of `Network.one_le_stock_history`.  `agreed_iff_none_able` assumes only
that every site has a neighbour and that a site decides from its own state whether it can act.

WHAT IS PROVED.
* `agreed_iff_none_able`: let each side of a contact report its own name while it can act and
  nobody otherwise.  All neighbours agree exactly when no site can act.  Collectors, connectedness
  and termination play no part, so the equivalence holds for every rule of this kind.
* `Network.payee_pays_again`: in a complete sequence, a register that receives a unit pays again
  after it.
* `Network.last_payment_collected`: the last payment of a complete sequence goes to a collector.
  `Network.last_service_collected`: so does every payment of the last working half-service.
* `Network.no_shared_reading`: given an unsettled opening that admits a complete sequence,
  no verdict on these shared records holds at exactly the settled states.  Just before the last
  payment a register can pay, just after it none can, and the shared records are the same.

WHAT IS OUTSIDE.  A reading that also uses a register's balance, or the gateways to the collectors.
-/

namespace OPH.PayRule

/-- **Agreement on who can still act.**  For any rule by which sites decide from their own state,
the reading "my own name if I can act, otherwise nobody" is agreed on all contacts exactly when no
site can act. -/
theorem agreed_iff_none_able {ι : Type*} {S : ι → Type*} (able : ∀ i, S i → Prop)
    [∀ i x, Decidable (able i x)] (adj : ι → ι → Prop) (hirr : ∀ i j, adj i j → i ≠ j)
    (hne : ∀ i, ∃ j, adj i j) (x : ∀ i, S i) :
    (∀ i j, adj i j →
        (if able i (x i) then some i else none) = (if able j (x j) then some j else none))
      ↔ ∀ i, ¬ able i (x i) := by
  constructor
  · intro h i hi
    obtain ⟨j, hij⟩ := hne i
    have e := h i j hij
    rw [if_pos hi] at e
    by_cases hj : able j (x j)
    · rw [if_pos hj] at e
      exact hirr i j hij (Option.some.inj e)
    · rw [if_neg hj] at e
      exact absurd e (Option.some_ne_none i)
  · intro h i j _
    rw [if_neg (h i), if_neg (h j)]

variable {V B P : Type*} [DecidableEq V]

omit [DecidableEq V] in
/-- Every payment of an issue is made by one of its senders. -/
theorem mem_of_mem_issuePays {l : List V} {b : Bank V B P} {h : V} (hh : h ∈ issuePays l b) :
    h ∈ l := by
  obtain ⟨g, hg, hm⟩ := List.mem_flatMap.1 hh
  rw [List.eq_of_mem_replicate hm]
  exact hg

namespace Network

variable (N : Network V)

/-- Payments by other registers take no unit from a register. -/
theorem stock_le_run_of_not_mem {x : V} : ∀ (l : List V) (s : State V), x ∉ l →
    s.stock x ≤ (N.run s l).stock x := by
  intro l
  induction l with
  | nil => intro s _; exact le_refl _
  | cons h l ih =>
    intro s hx
    have h1 : x ≠ h := fun e => hx (List.mem_cons.2 (Or.inl e))
    have h2 : x ∉ l := fun e => hx (List.mem_cons.2 (Or.inr e))
    exact le_trans (N.stock_le_pay_of_ne s h1) (ih (N.pay s h) h2)

/-- **Whoever receives a unit pays again.**  In a complete sequence from an opening in which every
register holds a unit, a register that receives a unit makes a payment after that one. -/
theorem payee_pays_again {s : State V} (hs : ∀ x, 1 ≤ s.stock x) {a b : List V} {h x : V}
    (hc : N.Complete s (a ++ h :: b)) (hx : N.near h ((N.run s a).hand h) = some x) : x ∈ b := by
  obtain ⟨hl, hend⟩ := hc
  obtain ⟨hl₁, hl₂⟩ := N.legal_append.mp hl
  have hh : 1 < (N.run s a).stock h := hl₂.1
  have h2 := N.one_le_stock_run hl₁ (hs x)
  have h3 : 2 ≤ (N.pay (N.run s a) h).stock x := by
    rw [pay_stock, if_pos hx]
    by_cases e : x = h
    · rw [if_pos e, e]
      omega
    · rw [if_neg e]
      omega
  by_contra hb
  have h4 := N.stock_le_run_of_not_mem b (N.pay (N.run s a) h) hb
  have h5 : (N.run s (a ++ h :: b)).stock x ≤ 1 := hend x
  rw [run_append] at h5
  have h6 : (N.run (N.pay (N.run s a) h) b).stock x ≤ 1 := h5
  omega

/-- **The last unit goes to a collector.** -/
theorem last_payment_collected {s : State V} (hs : ∀ x, 1 ≤ s.stock x) {l : List V} {h : V}
    (hc : N.Complete s (l ++ [h])) : N.near h ((N.run s l).hand h) = none := by
  cases e : N.near h ((N.run s l).hand h) with
  | none => rfl
  | some x => exact absurd (N.payee_pays_again hs hc e) List.not_mem_nil

/-- **A last block of one lane goes to collectors.**  If every link joins two lanes and all
payments of a complete sequence are made by one lane, each of them goes to a collector. -/
theorem last_block_collected {s : State V} (hs : ∀ x, 1 ≤ s.stock x) (lane : V → Bool)
    (hlink : ∀ u k v, N.near u k = some v → lane v ≠ lane u) {ℓ : Bool} {a b : List V} {h : V}
    (hlane : ∀ g ∈ a ++ h :: b, lane g = ℓ) (hc : N.Complete s (a ++ h :: b)) :
    N.near h ((N.run s a).hand h) = none := by
  cases e : N.near h ((N.run s a).hand h) with
  | none => rfl
  | some x =>
    exfalso
    have h1 := N.payee_pays_again hs hc e
    have h2 : lane x = ℓ :=
      hlane x (List.mem_append.2 (Or.inr (List.mem_cons.2 (Or.inr h1))))
    have h3 : lane h = ℓ := hlane h (List.mem_append.2 (Or.inr (List.mem_cons.2 (Or.inl rfl))))
    exact hlink h _ x e (h2.trans h3.symm)

/-- **No reading of the shared records tells settled from unsettled.**  `R l` is any record of the
history `l` that a payment to a collector leaves unchanged.  `C` is any verdict on that record,
such as "all neighbours agree", with any choice of reading on each contact.
No such verdict holds at exactly the settled states of all legal sequences. -/
theorem no_shared_reading {s : State V} (hs : ∀ x, 1 ≤ s.stock x) (hn : ¬ s.Settled)
    (hex : ∃ c, N.Complete s c) {ρ : Type*} (R : List V → ρ)
    (hR : ∀ l h, N.near h ((N.run s l).hand h) = none → R (l ++ [h]) = R l) :
    ¬ ∃ C : ρ → Prop, ∀ l, N.Legal s l → (C (R l) ↔ (N.run s l).Settled) := by
  rintro ⟨C, hC⟩
  obtain ⟨c, hc⟩ := hex
  rcases List.eq_nil_or_concat c with rfl | ⟨l, h, rfl⟩
  · exact hn hc.2
  · rw [List.concat_eq_append] at hc
    obtain ⟨hl₁, hl₂⟩ := N.legal_append.mp hc.1
    have hset : (N.run s l).Settled := by
      rw [← hC l hl₁, ← hR l h (N.last_payment_collected hs hc), hC _ hc.1]
      exact hc.2
    have h3 : 1 < (N.run s l).stock h := hl₂.1
    have h4 := hset h
    omega

variable [Fintype V] (Q : Records V B P)

/-- **The last working half-service pays collectors only.**  In the lane service of
`Service.lean`, take a half-service `n` after which every register holds at most one unit.  If
every register held a unit at the start, every payment of half-service `n` goes to a collector.
This conclusion concerns half-service `n` alone.  A later preparation can supply a fresh grant
and enable another payment.  No further payments occur if every subsequent preparation preserves
the ledger, as in the `hfix` hypothesis of `Network.service_ends`. -/
theorem last_service_collected (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V)
    (b₀ : Bank V B P) (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (hkeep : ∀ n (b : Bank V B P) x, 1 ≤ (b.regs x).stock → 1 ≤ ((prep n b).regs x).stock)
    (hs : ∀ x, 1 ≤ (b₀.regs x).stock) (n : ℕ)
    (hend : ∀ x, ((N.history Q prio prep sched b₀ (n + 1)).regs x).stock ≤ 1)
    {a b : List V} {h : V} (hp : N.paysAt Q prio prep sched b₀ n = a ++ h :: b) :
    N.near h ((N.run (N.ledger (prep n (N.history Q prio prep sched b₀ n))) a).hand h) = none := by
  have hm := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep
  obtain ⟨h1, h2⟩ := N.ledger_serve Q prio prep lane first sched b₀ hR hsched hb₀ hprep n
  have hq : ∀ u k, (prep n (N.history Q prio prep sched b₀ n)).mail u k = none :=
    fun u k => hprep n _ u k (hm n u k)
  have h3 : ∀ x, 1 ≤ (N.ledger (prep n (N.history Q prio prep sched b₀ n))).stock x := by
    intro x
    rw [N.ledger_stock_eq hq]
    exact hkeep n _ x
      (N.one_le_stock_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep hkeep (hs x) n)
  have h4 : (N.run (N.ledger (prep n (N.history Q prio prep sched b₀ n)))
      (N.paysAt Q prio prep sched b₀ n)).Settled := by
    rw [← h2]
    intro x
    rw [N.ledger_stock_eq (hm (n + 1))]
    exact hend x
  have h5 : ∀ g ∈ N.paysAt Q prio prep sched b₀ n, lane g = laneAt first n := by
    intro g hg
    exact ((hsched n (prep n (N.history Q prio prep sched b₀ n))).1.2 g).1
      (mem_of_mem_issuePays hg)
  rw [hp] at h1 h4 h5
  exact N.last_block_collected h3 lane hR.link h5 ⟨h1, h4⟩

end Network

end OPH.PayRule

#print axioms OPH.PayRule.agreed_iff_none_able
#print axioms OPH.PayRule.Network.payee_pays_again
#print axioms OPH.PayRule.Network.last_payment_collected
#print axioms OPH.PayRule.Network.last_service_collected
#print axioms OPH.PayRule.Network.no_shared_reading
