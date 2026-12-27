import ObserverPatchHolography.PayRule.Lanes

/-!
# The repair law: the service ends

WHAT IS READ.  The bank of `ObserverPatchHolography.PayRule.Lanes`: every register with its stock,
hand and payment counts, the unit in flight in the slot of every side of a payer and the units that
the collectors keep.  A unit is pending while it waits in a slot.  The ledger of a bank
(`Network.ledger`) is the state of `ObserverPatchHolography.PayRule.Settlement` in which every
pending unit is counted at the register it waits for.

WHAT IS ASSUMED.  The network is finite.  The lane rule (`Network.LaneRule`): every working link
joins two registers of different lanes, and the priority list of every receiver names every gateway
that leads to it, each once.  Every half-service lists the registers of the issuing lane once each
as senders and the registers of the other lane once each as receivers (`LaneSchedule`).  No unit is
in flight in the bank at the start, and a preparation puts no unit into an empty slot.  For the end
of the service: every register has a path of gateways to a collector (`Network.Drains`), and from
half-service `n₀` on the preparation leaves the ledger as it is: the grants have arrived and every
unit that the preparation holds back has been released.

WHAT IS PROVED.
* `Network.ledger_payBank`: an issued payment changes the ledger as one atomic payment does, when
  the payer holds a unit and the slot of its hand is empty.  `Network.ledger_receive`: a receipt
  leaves the ledger unchanged.
* `Network.total_payBank`, `Network.ledger_total`: the working stocks, the pending units and the
  units collected add up to the same number before and after every issued payment, and a receipt
  moves pending units into stocks one for one.
* `Network.half_ledger`: a half-service is one legal sequence of atomic payments, every sender in
  the order of the schedule as often as its visit allows, and after it no unit is pending.
* `Network.mail_history`: no unit is pending at the start of any half-service.
* `Network.exists_quiet`: after half-service `n₀` two successive half-services make no payment.
* `Network.service_ends`: after such a pair the ledger is the final state of a complete sequence
  of atomic payments from the ledger at half-service `n₀`.  No register holds more than one unit,
  and every register that held a unit at the start of half-service `n₀` holds exactly one.
  `Network.one_le_stock_history`: a register that holds a unit keeps one through the service when
  no preparation takes the last unit of a register.

A half-service and a position in a list of work are work indices.  They are no time of any
observer.
-/

namespace OPH.PayRule

/-- If `f'` agrees with `f` away from `a`, the two sums differ by the values at `a`. -/
theorem sum_swap_one {α : Type*} [Fintype α] [DecidableEq α] (f f' : α → ℕ) (a : α)
    (h : ∀ g, g ≠ a → f' g = f g) : ∑ g, f' g + f a = ∑ g, f g + f' a := by
  have h1 := Finset.add_sum_erase Finset.univ f' (Finset.mem_univ a)
  have h2 := Finset.add_sum_erase Finset.univ f (Finset.mem_univ a)
  have h3 : ∑ x ∈ Finset.univ.erase a, f' x = ∑ x ∈ Finset.univ.erase a, f x :=
    Finset.sum_congr rfl (fun g hg => h g (Finset.ne_of_mem_erase hg))
  omega

/-- A list that is not empty has at least one entry. -/
theorem one_le_length {α : Type*} {l : List α} (h : l ≠ []) : 1 ≤ l.length := by
  cases l with
  | nil => exact absurd rfl h
  | cons a t => exact Nat.succ_le_succ (Nat.zero_le _)

/-- The lanes alternate: the lane that issues in half-service `n + 1` is the other lane. -/
theorem laneAt_succ (first : Bool) (n : ℕ) : laneAt first (n + 1) = !laneAt first n := by
  unfold laneAt
  by_cases h : n % 2 = 0
  · have h' : ¬ (n + 1) % 2 = 0 := by omega
    rw [if_neg h', if_pos h]
  · have h' : (n + 1) % 2 = 0 := by omega
    rw [if_pos h', if_neg h, Bool.not_not]

variable {V B P : Type*} [DecidableEq V]

omit [DecidableEq V] in
/-- A debit takes one unit from the stock. -/
theorem Records.payReg_stock (Q : Records V B P) (h : V) (r : Reg V B P) :
    (Q.payReg h r).stock = r.stock - 1 := rfl

omit [DecidableEq V] in
/-- A debit raises the count of the side that the hand shows. -/
theorem Records.payReg_sent (Q : Records V B P) (h : V) (r : Reg V B P) :
    (Q.payReg h r).sent = Function.update r.sent r.hand (r.sent r.hand + 1) := rfl

omit [DecidableEq V] in
/-- Credits for the arrivals `l` raise the stock by their number and leave the hand and the
payment counts as they are. -/
theorem Records.foldl_creditOwn (Q : Records V B P) (v : V) :
    ∀ (l : List (V × Fin 3 × ℕ × P)) (r : Reg V B P),
      (l.foldl (Q.creditOwn v) r).stock = r.stock + l.length
        ∧ (l.foldl (Q.creditOwn v) r).hand = r.hand
        ∧ (l.foldl (Q.creditOwn v) r).sent = r.sent := by
  intro l
  induction l with
  | nil => exact fun r => ⟨rfl, rfl, rfl⟩
  | cons a l ih =>
    intro r
    obtain ⟨h1, h2, h3⟩ := ih (Q.creditOwn v r a)
    refine ⟨?_, h2, h3⟩
    rw [List.foldl_cons, h1, List.length_cons]
    show r.stock + 1 + l.length = r.stock + (l.length + 1)
    omega

/-- The payments of the issue of the senders `l` from the bank `b`, in their order: every sender
as often as its visit allows. -/
def issuePays (l : List V) (b : Bank V B P) : List V :=
  l.flatMap (fun h => List.replicate (visits (b.regs h).stock) h)

omit [DecidableEq V] in
/-- The payments of an issue depend on the stocks of the senders and on nothing else. -/
theorem issuePays_congr {l : List V} {b b' : Bank V B P}
    (h : ∀ g ∈ l, (b'.regs g).stock = (b.regs g).stock) : issuePays l b' = issuePays l b := by
  induction l with
  | nil => rfl
  | cons g l ih =>
    show List.replicate (visits (b'.regs g).stock) g ++ issuePays l b'
      = List.replicate (visits (b.regs g).stock) g ++ issuePays l b
    rw [h g (List.mem_cons.2 (Or.inl rfl)), ih (fun x hx => h x (List.mem_cons.2 (Or.inr hx)))]

omit [DecidableEq V] in
/-- An issue without a payment: every sender holds at most one unit. -/
theorem stock_le_one_of_issuePays_nil {l : List V} {b : Bank V B P} (h : issuePays l b = []) :
    ∀ x ∈ l, (b.regs x).stock ≤ 1 := by
  induction l with
  | nil => intro x hx; simp at hx
  | cons g l ih =>
    have h' : List.replicate (visits (b.regs g).stock) g ++ issuePays l b = [] := h
    have hlen := congrArg List.length h'
    rw [List.length_append, List.length_replicate, List.length_nil] at hlen
    have hrest : issuePays l b = [] := by
      cases e : issuePays l b with
      | nil => rfl
      | cons a t =>
        rw [e, List.length_cons] at hlen
        omega
    intro x hx
    rcases List.mem_cons.1 hx with e | hx
    · rw [e]
      have hv : visits (b.regs g).stock = 0 := by omega
      rw [visits, Nat.min_def] at hv
      split_ifs at hv
      omega
    · exact ih hrest x hx

namespace Network

variable (N : Network V)

/-- The lane rule on a network with priority lists: every working link joins two registers of
different lanes, and the priority list of every receiver names every gateway that leads to it,
each once. -/
structure LaneRule (prio : V → List (V × Fin 3)) (lane : V → Bool) : Prop where
  /-- Every working link joins two registers of different lanes. -/
  link : ∀ u k v, N.near u k = some v → lane v ≠ lane u
  /-- No priority list names a gateway twice. -/
  nodup : ∀ v, (prio v).Nodup
  /-- The priority list of a receiver names every gateway that leads to it. -/
  complete : ∀ u k v, N.near u k = some v → (u, k) ∈ prio v

/-- One if the slot of side `g.2` of register `g.1` holds a unit for register `x`, zero
otherwise. -/
def waits (b : Bank V B P) (x : V) (g : V × Fin 3) : ℕ :=
  if N.near g.1 g.2 = some x ∧ (b.mail g.1 g.2).isSome = true then 1 else 0

variable (Q : Records V B P)

/-! ## Slots -/

/-- A payment of `h` changes no slot other than the slot of the side that its hand shows. -/
theorem payBank_mail_of_ne {h u : V} {k : Fin 3} (b : Bank V B P)
    (hne : ¬ (u = h ∧ k = (b.regs h).hand)) : (N.payBank Q h b).mail u k = b.mail u k := by
  rw [payBank_mail]
  by_cases e : u = h
  · have hk : k ≠ (b.regs h).hand := fun hk => hne ⟨e, hk⟩
    rw [e, Function.update_apply, if_pos rfl]
    unfold payOut
    split_ifs <;> first | rfl | exact Function.update_of_ne hk _ _
  · rw [Function.update_of_ne e]

/-- A payment of `h` leaves an empty slot empty unless it is the slot of `h` toward a working
register. -/
theorem payBank_mail_none {h u : V} {k : Fin 3} (b : Bank V B P) (hb : b.mail u k = none)
    (hu : u ≠ h ∨ N.near u k = none) : (N.payBank Q h b).mail u k = none := by
  by_cases e : u = h ∧ k = (b.regs h).hand
  · obtain ⟨rfl, rfl⟩ := e
    have hn := hu.resolve_left (fun h' => h' rfl)
    rw [payBank_mail, Function.update_apply, if_pos rfl]
    unfold payOut
    rw [if_pos hn]
    exact hb
  · rw [N.payBank_mail_of_ne Q b e]
    exact hb

/-- Payments of `h` leave an empty slot empty unless it is a slot of `h` toward a working
register. -/
theorem iterate_payBank_mail_none {h u : V} {k : Fin 3} (hu : u ≠ h ∨ N.near u k = none) :
    ∀ (m : ℕ) (b : Bank V B P), b.mail u k = none → ((N.payBank Q h)^[m] b).mail u k = none := by
  intro m
  induction m with
  | zero => exact fun b hb => hb
  | succ m ih =>
    intro b hb
    rw [Function.iterate_succ_apply]
    exact ih _ (N.payBank_mail_none Q b hb hu)

/-- The issues of the senders `l` leave an empty slot empty unless it is a slot of a sender toward
a working register. -/
theorem issueAll_mail_none {u : V} {k : Fin 3} :
    ∀ (l : List V) (b : Bank V B P), b.mail u k = none → (u ∉ l ∨ N.near u k = none) →
      (N.issueAll Q l b).mail u k = none := by
  intro l
  induction l with
  | nil => exact fun b hb _ => hb
  | cons h l ih =>
    intro b hb hu
    have hu' : u ≠ h ∨ N.near u k = none :=
      hu.imp (fun hu e => hu (List.mem_cons.2 (Or.inl e))) id
    exact ih _ (N.iterate_payBank_mail_none Q hu' (visits (b.regs h).stock) b hb)
      (hu.imp (fun hu hl => hu (List.mem_cons.2 (Or.inr hl))) id)

/-- A receipt leaves an empty slot empty. -/
theorem receive_mail_none (prio : V → List (V × Fin 3)) (v : V) {u : V} {k : Fin 3}
    (b : Bank V B P) (hb : b.mail u k = none) : (N.receive Q prio v b).mail u k = none := by
  rw [receive_mail]
  split_ifs <;> first | rfl | exact hb

/-- Receipts leave an empty slot empty. -/
theorem receiveAll_mail_none (prio : V → List (V × Fin 3)) {u : V} {k : Fin 3} :
    ∀ (l : List V) (b : Bank V B P), b.mail u k = none →
      (N.receiveAll Q prio l b).mail u k = none := by
  intro l
  induction l with
  | nil => exact fun b hb => hb
  | cons v l ih => exact fun b hb => ih _ (N.receive_mail_none Q prio v b hb)

/-- After the receipt of `v` every slot of a gateway that leads to `v` and that its priority list
names is empty, and later receipts keep it empty. -/
theorem receiveAll_mail_of_mem (prio : V → List (V × Fin 3)) {u v : V} {k : Fin 3}
    (hn : N.near u k = some v) (hp : (u, k) ∈ prio v) :
    ∀ (l : List V) (b : Bank V B P), v ∈ l → (N.receiveAll Q prio l b).mail u k = none := by
  intro l
  induction l with
  | nil => intro b hv; simp at hv
  | cons w l ih =>
    intro b hv
    by_cases e : w = v
    · have h0 : (N.receive Q prio w b).mail u k = none := by
        rw [receive_mail, e]
        exact if_pos ⟨hn, hp⟩
      exact N.receiveAll_mail_none Q prio l _ h0
    · exact ih _ ((List.mem_cons.1 hv).resolve_left (fun h => e h.symm))

/-- A payment of `h` changes no slot other than the slot of its hand. -/
theorem waits_payBank_of_ne {h : V} (b : Bank V B P) (x : V) {g : V × Fin 3}
    (hg : g ≠ (h, (b.regs h).hand)) : N.waits (N.payBank Q h b) x g = N.waits b x g := by
  have e : (N.payBank Q h b).mail g.1 g.2 = b.mail g.1 g.2 :=
    N.payBank_mail_of_ne Q b (fun hc => hg (Prod.ext hc.1 hc.2))
  unfold waits
  rw [e]

/-- After a payment of `h` into its empty slot, the slot holds a unit for the register behind the
side of the hand. -/
theorem waits_payBank_self {h : V} (b : Bank V B P) (x : V)
    (hm : b.mail h (b.regs h).hand = none) :
    N.waits (N.payBank Q h b) x (h, (b.regs h).hand)
      = if N.near h (b.regs h).hand = some x then 1 else 0 := by
  have hslot : ((N.payBank Q h b).mail h (b.regs h).hand).isSome = true
      ↔ N.near h (b.regs h).hand ≠ none := by
    rw [payBank_mail, Function.update_apply, if_pos rfl]
    unfold payOut
    by_cases hn : N.near h (b.regs h).hand = none
    · rw [if_pos hn, hm]
      simp [hn]
    · rw [if_neg hn]
      simp [hn]
  show (if N.near h (b.regs h).hand = some x
      ∧ ((N.payBank Q h b).mail h (b.regs h).hand).isSome = true then 1 else 0) = _
  by_cases hx : N.near h (b.regs h).hand = some x
  · have hn : N.near h (b.regs h).hand ≠ none := by rw [hx]; exact Option.some_ne_none x
    rw [if_pos (And.intro hx (hslot.2 hn)), if_pos hx]
  · rw [if_neg (show ¬ (N.near h (b.regs h).hand = some x
      ∧ ((N.payBank Q h b).mail h (b.regs h).hand).isSome = true) from fun hc => hx hc.1),
      if_neg hx]

/-- The units for `v` behind the gateway `a`: one arrival in the list of arrivals exactly when
the slot holds a unit for `v`. -/
theorem length_filterMap_arrival_cons (v : V) (b : Bank V B P) (a : V × Fin 3)
    (l : List (V × Fin 3)) :
    ((a :: l).filterMap (N.arrival v b)).length
      = (l.filterMap (N.arrival v b)).length + N.waits b v a := by
  by_cases hn : N.near a.1 a.2 = some v
  · cases hm : b.mail a.1 a.2 with
    | none =>
      have e : N.arrival v b a = none := by simp [arrival, hn, hm]
      have w : N.waits b v a = 0 := by simp [waits, hm]
      simp [e, w]
    | some m =>
      have e : N.arrival v b a = some (a.1, a.2, m.1, m.2) := by simp [arrival, hn, hm]
      have w : N.waits b v a = 1 := by simp [waits, hn, hm]
      simp [e, w]
  · have e : N.arrival v b a = none := by simp [arrival, hn]
    have w : N.waits b v a = 0 := by simp [waits, hn]
    simp [e, w]

/-- After the receipt of `v` a slot holds a unit for `x` exactly when it did before, unless it is
a slot toward `v` that the priority list of `v` names. -/
theorem waits_receive (prio : V → List (V × Fin 3)) (v x : V) (b : Bank V B P)
    (g : V × Fin 3) :
    N.waits (N.receive Q prio v b) x g
      = if N.near g.1 g.2 = some v ∧ g ∈ prio v then 0 else N.waits b x g := by
  by_cases c : N.near g.1 g.2 = some v ∧ g ∈ prio v
  · have e : (N.receive Q prio v b).mail g.1 g.2 = none := by
      rw [receive_mail]
      exact if_pos c
    have c' : ¬ (N.near g.1 g.2 = some x
        ∧ ((N.receive Q prio v b).mail g.1 g.2).isSome = true) := by
      rw [e]
      exact fun hc => Bool.false_ne_true hc.2
    rw [if_pos c]
    exact if_neg c'
  · have e : (N.receive Q prio v b).mail g.1 g.2 = b.mail g.1 g.2 := by
      rw [receive_mail]
      exact if_neg c
    rw [if_neg c]
    unfold waits
    rw [e]

/-! ## The ledger -/

variable [Fintype V]

/-- The units pending for register `x`: the units that wait in slots of sides that lead to `x`. -/
def pend (b : Bank V B P) (x : V) : ℕ := ∑ g : V × Fin 3, N.waits b x g

/-- The ledger of a bank: the state of the atomic payments in which every pending unit is counted
at the register it waits for. -/
def ledger (b : Bank V B P) : State V where
  stock x := (b.regs x).stock + N.pend b x
  hand x := (b.regs x).hand
  sent x := (b.regs x).sent
  collected := b.collected

/-- With no unit in flight nothing is pending. -/
theorem pend_eq_zero {b : Bank V B P} (hb : ∀ u k, b.mail u k = none) (x : V) :
    N.pend b x = 0 := by
  unfold pend
  refine Finset.sum_eq_zero (fun g _ => ?_)
  unfold waits
  rw [hb]
  exact if_neg (fun hc => Bool.false_ne_true hc.2)

/-- With no unit in flight the ledger holds the stocks of the registers. -/
theorem ledger_stock_eq {b : Bank V B P} (hb : ∀ u k, b.mail u k = none) (x : V) :
    (N.ledger b).stock x = (b.regs x).stock := by
  show (b.regs x).stock + N.pend b x = _
  rw [N.pend_eq_zero hb, Nat.add_zero]

/-- The units of the ledger: the working stocks and the pending units. -/
theorem ledger_total (b : Bank V B P) :
    (N.ledger b).total = ∑ x, (b.regs x).stock + ∑ x, N.pend b x := by
  show ∑ x, ((b.regs x).stock + N.pend b x) = _
  exact Finset.sum_add_distrib

/-- A payment of `h` into its empty slot adds one pending unit for the register behind the side of
its hand. -/
theorem pend_payBank {h : V} (b : Bank V B P) (x : V) (hm : b.mail h (b.regs h).hand = none) :
    N.pend (N.payBank Q h b) x
      = N.pend b x + if N.near h (b.regs h).hand = some x then 1 else 0 := by
  have h0 : N.waits b x (h, (b.regs h).hand) = 0 := by
    show (if N.near h (b.regs h).hand = some x
      ∧ (b.mail h (b.regs h).hand).isSome = true then 1 else 0) = 0
    rw [hm]
    exact if_neg (fun hc => Bool.false_ne_true hc.2)
  have key := sum_swap_one (N.waits b x) (N.waits (N.payBank Q h b) x) (h, (b.regs h).hand)
    (fun g hg => N.waits_payBank_of_ne Q b x hg)
  rw [h0, N.waits_payBank_self Q b x hm] at key
  unfold pend
  omega

/-- **An issued payment is an atomic payment of the ledger.**  When the payer holds a unit and the
slot of its hand is empty, one payment in the bank changes the ledger as one payment of the atomic
model: the unit counts at once at the register it waits for, or at the collectors. -/
theorem ledger_payBank {h : V} (b : Bank V B P) (hs : 1 ≤ (b.regs h).stock)
    (hm : b.mail h (b.regs h).hand = none) :
    N.ledger (N.payBank Q h b) = N.pay (N.ledger b) h := by
  refine State.ext ?_ ?_ ?_ ?_
  · funext x
    show ((N.payBank Q h b).regs x).stock + N.pend (N.payBank Q h b) x
      = (if x = h then (b.regs x).stock + N.pend b x - 1 else (b.regs x).stock + N.pend b x)
        + (if N.near h (b.regs h).hand = some x then 1 else 0)
    rw [N.pend_payBank Q b x hm, payBank_regs, Function.update_apply]
    by_cases e : x = h
    · rw [if_pos e, if_pos e, Records.payReg_stock, e]
      omega
    · rw [if_neg e, if_neg e]
      omega
  · funext x
    show ((N.payBank Q h b).regs x).hand = if x = h then (b.regs h).hand + 1 else (b.regs x).hand
    rw [payBank_regs, Function.update_apply]
    by_cases e : x = h
    · rw [if_pos e, if_pos e, Records.payReg_hand]
    · rw [if_neg e, if_neg e]
  · funext x k
    show ((N.payBank Q h b).regs x).sent k
      = (b.regs x).sent k + (if x = h then (if k = (b.regs h).hand then 1 else 0) else 0)
    rw [payBank_regs, Function.update_apply]
    by_cases e : x = h
    · rw [if_pos e, if_pos e, Records.payReg_sent, Function.update_apply, e]
      by_cases hk : k = (b.regs h).hand
      · rw [if_pos hk, if_pos hk, hk]
      · rw [if_neg hk, if_neg hk, Nat.add_zero]
    · rw [if_neg e, if_neg e, Nat.add_zero]
  · rfl

/-- **Units are kept by an issued payment.**  The working stocks, the pending units and the units
collected add up to the same number before and after a payment of a register that holds a unit
into its empty slot. -/
theorem total_payBank {h : V} (b : Bank V B P) (hs : 1 ≤ (b.regs h).stock)
    (hm : b.mail h (b.regs h).hand = none) :
    (N.ledger (N.payBank Q h b)).total + (N.ledger (N.payBank Q h b)).collected
      = (N.ledger b).total + (N.ledger b).collected := by
  rw [N.ledger_payBank Q b hs hm]
  exact N.total_pay (N.ledger b) (le_trans hs (Nat.le_add_right _ _))

/-- **A visit is a legal sequence of atomic payments.**  `m ≤ 3` payments of `h` from a register
that holds more than `m` units, with empty slots on the sides that its hand will show, are legal
on the ledger and change it as the atomic payments do. -/
theorem ledger_iterate (h : V) : ∀ (m : ℕ) (b : Bank V B P), m ≤ 3 → m ≤ (b.regs h).stock - 1 →
    (∀ i : Fin 3, i.val < m → b.mail h ((b.regs h).hand + i) = none) →
    N.Legal (N.ledger b) (List.replicate m h)
      ∧ N.ledger ((N.payBank Q h)^[m] b) = N.run (N.ledger b) (List.replicate m h) := by
  have hfin0 : ∀ a : Fin 3, a + 0 = a := by decide
  have hfin1 : ∀ a i : Fin 3, i.val < 2 → a + 1 + i ≠ a := by decide
  have hfin2 : ∀ i : Fin 3, i.val < 2 → (1 + i).val = i.val + 1 := by decide
  have hfin3 : ∀ a i : Fin 3, a + 1 + i = a + (1 + i) := by decide
  intro m
  induction m with
  | zero => exact fun b _ _ _ => ⟨trivial, rfl⟩
  | succ m ih =>
    intro b h3 hs hm
    have hs1 : 1 ≤ (b.regs h).stock := by omega
    have hm0 : b.mail h (b.regs h).hand = none := by
      have h0 := hm 0 (Nat.succ_pos m)
      rwa [hfin0] at h0
    have e := N.ledger_payBank Q b hs1 hm0
    have hreg : (N.payBank Q h b).regs h = Q.payReg h (b.regs h) := by
      rw [payBank_regs, Function.update_apply, if_pos rfl]
    obtain ⟨ihl, ihr⟩ := ih (N.payBank Q h b) (by omega)
      (by rw [hreg, Records.payReg_stock]; omega)
      (by
        intro i hi
        rw [hreg, Records.payReg_hand]
        have hi2 : i.val < 2 := by omega
        have hne : ¬ (h = h ∧ (b.regs h).hand + 1 + i = (b.regs h).hand) :=
          fun hc => hfin1 _ i hi2 hc.2
        rw [N.payBank_mail_of_ne Q b hne, hfin3]
        exact hm (1 + i) (by rw [hfin2 i hi2]; omega))
    have hl : N.Legal (N.ledger b) (h :: List.replicate m h) :=
      ⟨by show 1 < (b.regs h).stock + N.pend b h; omega, by rw [← e]; exact ihl⟩
    refine ⟨hl, ?_⟩
    rw [Function.iterate_succ_apply, ihr, e, List.replicate_succ, run_cons]

/-- **The issue of one sender is a legal sequence of atomic payments.**  With the slots of the
sender empty, its issue is legal on the ledger and changes it as `visits s` atomic payments of the
sender do, where `s` is its stock. -/
theorem ledger_issue (h : V) (b : Bank V B P) (hm : ∀ k, b.mail h k = none) :
    N.Legal (N.ledger b) (List.replicate (visits (b.regs h).stock) h)
      ∧ N.ledger (N.issue Q h b)
        = N.run (N.ledger b) (List.replicate (visits (b.regs h).stock) h) :=
  N.ledger_iterate Q h _ b (min_le_left _ _) (min_le_right _ _) (fun _ _ => hm _)

/-- **The issue of the senders is a legal sequence of atomic payments.**  Senders that are named
once each and whose slots are empty issue a legal sequence of atomic payments of the ledger: every
sender in the order of the list as often as its visit allows. -/
theorem ledger_issueAll : ∀ (l : List V) (b : Bank V B P), l.Nodup →
    (∀ h ∈ l, ∀ k, b.mail h k = none) →
    N.Legal (N.ledger b) (issuePays l b)
      ∧ N.ledger (N.issueAll Q l b) = N.run (N.ledger b) (issuePays l b) := by
  intro l
  induction l with
  | nil => exact fun b _ _ => ⟨trivial, rfl⟩
  | cons h l ih =>
    intro b hnd hm
    obtain ⟨hh, hnd'⟩ := List.nodup_cons.1 hnd
    obtain ⟨l1, e1⟩ := N.ledger_issue Q h b (hm h (List.mem_cons.2 (Or.inl rfl)))
    have hne : ∀ g ∈ l, h ≠ g := fun g hg e => hh (by rw [e]; exact hg)
    have hpays : issuePays l (N.issue Q h b) = issuePays l b :=
      issuePays_congr (fun g hg => by
        show (((N.payBank Q h)^[visits (b.regs h).stock] b).regs g).stock = _
        rw [N.iterate_payBank_regs_of_ne Q (hne g hg)])
    obtain ⟨l2, e2⟩ := ih (N.issue Q h b) hnd' (fun g hg k => by
      show ((N.payBank Q h)^[visits (b.regs h).stock] b).mail g k = none
      rw [N.iterate_payBank_mail_of_ne Q (hne g hg)]
      exact hm g (List.mem_cons.2 (Or.inr hg)) k)
    rw [hpays] at l2 e2
    have e3 : issuePays (h :: l) b
        = List.replicate (visits (b.regs h).stock) h ++ issuePays l b := rfl
    rw [e3, N.legal_append, N.run_append, ← e1]
    exact ⟨⟨l1, l2⟩, e2⟩

/-- The arrivals at `v` read from a list of gateways named once each, and the units for `v` behind
gateways outside the list, are all units pending for `v`. -/
theorem arrivals_length_add (v : V) (b : Bank V B P) : ∀ (l : List (V × Fin 3)), l.Nodup →
    (l.filterMap (N.arrival v b)).length
      + ∑ g : V × Fin 3, (if g ∈ l then 0 else N.waits b v g) = N.pend b v := by
  intro l
  induction l with
  | nil =>
    intro _
    unfold pend
    simp
  | cons a l ih =>
    intro hnd
    obtain ⟨ha, hl⟩ := List.nodup_cons.1 hnd
    have key := sum_swap_one (fun g => if g ∈ l then 0 else N.waits b v g)
      (fun g => if g ∈ a :: l then 0 else N.waits b v g) a (fun g hg => by
        simp only [List.mem_cons, hg, false_or])
    have e1 : (if a ∈ l then 0 else N.waits b v a) = N.waits b v a := if_neg ha
    have e2 : (if a ∈ a :: l then 0 else N.waits b v a) = 0 :=
      if_pos (List.mem_cons.2 (Or.inl rfl))
    simp only [e1, e2] at key
    rw [N.length_filterMap_arrival_cons]
    have := ih hl
    omega

/-- After the receipt of `v` the units pending for `v` are those behind gateways that its
priority list does not name. -/
theorem pend_receive_self (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P) :
    N.pend (N.receive Q prio v b) v
      = ∑ g : V × Fin 3, (if g ∈ prio v then 0 else N.waits b v g) := by
  unfold pend
  refine Finset.sum_congr rfl (fun g _ => ?_)
  rw [N.waits_receive Q prio v v b g]
  by_cases hp : g ∈ prio v
  · rw [if_pos hp]
    by_cases hn : N.near g.1 g.2 = some v
    · rw [if_pos (show N.near g.1 g.2 = some v ∧ g ∈ prio v from ⟨hn, hp⟩)]
    · rw [if_neg (show ¬ (N.near g.1 g.2 = some v ∧ g ∈ prio v) from fun hc => hn hc.1)]
      unfold waits
      rw [if_neg (show ¬ (N.near g.1 g.2 = some v ∧ (b.mail g.1 g.2).isSome = true) from
        fun hc => hn hc.1)]
  · rw [if_neg hp, if_neg (show ¬ (N.near g.1 g.2 = some v ∧ g ∈ prio v) from fun hc => hp hc.2)]

/-- The receipt of `v` leaves the units pending for every other register as they are. -/
theorem pend_receive_of_ne (prio : V → List (V × Fin 3)) {x v : V} (hxv : x ≠ v)
    (b : Bank V B P) : N.pend (N.receive Q prio v b) x = N.pend b x := by
  unfold pend
  refine Finset.sum_congr rfl (fun g _ => ?_)
  rw [N.waits_receive Q prio v x b g]
  by_cases c : N.near g.1 g.2 = some v ∧ g ∈ prio v
  · rw [if_pos c]
    unfold waits
    rw [if_neg (show ¬ (N.near g.1 g.2 = some x ∧ (b.mail g.1 g.2).isSome = true) from
      fun hc => hxv (Option.some_inj.mp (hc.1.symm.trans c.1)))]
  · rw [if_neg c]

/-- **A receipt keeps the ledger.**  When the priority list of `v` names each gateway once, the
receipt of `v` moves its pending units that the list names into its stock one for one and changes
nothing else that the ledger reads. -/
theorem ledger_receive (prio : V → List (V × Fin 3)) (v : V) (b : Bank V B P)
    (hp : (prio v).Nodup) : N.ledger (N.receive Q prio v b) = N.ledger b := by
  have hf := Q.foldl_creditOwn v (N.arrivals prio v b) (b.regs v)
  refine State.ext ?_ ?_ ?_ rfl
  · funext x
    show ((N.receive Q prio v b).regs x).stock + N.pend (N.receive Q prio v b) x
      = (b.regs x).stock + N.pend b x
    rw [receive_regs, Function.update_apply]
    by_cases e : x = v
    · rw [if_pos e, e, hf.1, N.pend_receive_self Q prio v b]
      have := N.arrivals_length_add v b (prio v) hp
      unfold arrivals
      omega
    · rw [if_neg e, N.pend_receive_of_ne Q prio e b]
  · funext x
    show ((N.receive Q prio v b).regs x).hand = (b.regs x).hand
    rw [receive_regs, Function.update_apply]
    by_cases e : x = v
    · rw [if_pos e, e]
      exact hf.2.1
    · rw [if_neg e]
  · funext x
    show ((N.receive Q prio v b).regs x).sent = (b.regs x).sent
    rw [receive_regs, Function.update_apply]
    by_cases e : x = v
    · rw [if_pos e, e]
      exact hf.2.2
    · rw [if_neg e]

/-- Receipts keep the ledger. -/
theorem ledger_receiveAll (prio : V → List (V × Fin 3)) (hprio : ∀ v, (prio v).Nodup) :
    ∀ (l : List V) (b : Bank V B P), N.ledger (N.receiveAll Q prio l b) = N.ledger b := by
  intro l
  induction l with
  | nil => exact fun b => rfl
  | cons v l ih => exact fun b => (ih _).trans (N.ledger_receive Q prio v b (hprio v))

/-! ## A half-service -/

/-- **A half-service is a legal sequence of atomic payments, and it delivers every unit.**  Under
the lane rule, with no unit in flight at its start, a half-service of lane `ℓ` changes the ledger
as the atomic payments of its issue do, and these payments are legal.  After the receipt no unit
is in flight. -/
theorem half_ledger (prio : V → List (V × Fin 3)) (lane : V → Bool) (ℓ : Bool)
    (hR : N.LaneRule prio lane) {senders receivers : List V}
    (hs : Enumerates senders (fun x => lane x = ℓ))
    (hr : Enumerates receivers (fun x => lane x ≠ ℓ))
    (b : Bank V B P) (hb : ∀ u k, b.mail u k = none) :
    N.Legal (N.ledger b) (issuePays senders b)
      ∧ N.ledger (N.half Q prio senders receivers b) = N.run (N.ledger b) (issuePays senders b)
      ∧ ∀ u k, (N.half Q prio senders receivers b).mail u k = none := by
  obtain ⟨hl, he⟩ := N.ledger_issueAll Q senders b hs.1 (fun h _ k => hb h k)
  refine ⟨hl, ?_, ?_⟩
  · unfold half
    rw [N.ledger_receiveAll Q prio hR.nodup]
    exact he
  · intro u k
    unfold half
    cases hn : N.near u k with
    | none =>
      exact N.receiveAll_mail_none Q prio receivers _
        (N.issueAll_mail_none Q senders b (hb u k) (Or.inr hn))
    | some v =>
      by_cases hu : u ∈ senders
      · have hv : v ∈ receivers := by
          rw [hr.2 v]
          have h1 := (hs.2 u).1 hu
          have h2 := hR.link u k v hn
          rw [h1] at h2
          exact h2
        exact N.receiveAll_mail_of_mem Q prio hn (hR.complete u k v hn) receivers _ hv
      · exact N.receiveAll_mail_none Q prio receivers _
          (N.issueAll_mail_none Q senders b (hb u k) (Or.inl hu))

/-! ## The service -/

/-- The payments of half-service `n` of a service, in their order: the issue of every sender that
the schedule lists, from the bank that the preparation leaves. -/
def paysAt (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (n : ℕ) : List V :=
  issuePays (sched n (prep n (N.history Q prio prep sched b₀ n))).1
    (prep n (N.history Q prio prep sched b₀ n))

/-- **No unit is pending between half-services.**  Under the lane rule, with no unit in flight at
the start and a preparation that puts no unit into an empty slot, no unit is in flight at the start
of any half-service. -/
theorem mail_history (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V)
    (b₀ : Bank V B P) (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none) :
    ∀ n u k, (N.history Q prio prep sched b₀ n).mail u k = none := by
  intro n
  induction n with
  | zero => exact hb₀
  | succ n ih =>
    rw [history_succ]
    exact (N.half_ledger Q prio lane (laneAt first n) hR
      (hsched n (prep n (N.history Q prio prep sched b₀ n))).1
      (hsched n (prep n (N.history Q prio prep sched b₀ n))).2 _
      (fun u k => hprep n _ u k (ih u k))).2.2

/-- **Every half-service is a legal sequence of atomic payments.**  The ledger after half-service
`n` is the ledger that the preparation leaves, changed by the legal atomic payments of the
half-service. -/
theorem ledger_serve (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V)
    (b₀ : Bank V B P) (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n : ℕ) :
    N.Legal (N.ledger (prep n (N.history Q prio prep sched b₀ n)))
        (N.paysAt Q prio prep sched b₀ n)
      ∧ N.ledger (N.history Q prio prep sched b₀ (n + 1))
        = N.run (N.ledger (prep n (N.history Q prio prep sched b₀ n)))
            (N.paysAt Q prio prep sched b₀ n) := by
  have hm := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep n
  obtain ⟨h1, h2, -⟩ := N.half_ledger Q prio lane (laneAt first n) hR
    (hsched n (prep n (N.history Q prio prep sched b₀ n))).1
    (hsched n (prep n (N.history Q prio prep sched b₀ n))).2 _
    (fun u k => hprep n _ u k (hm u k))
  refine ⟨h1, ?_⟩
  rw [history_succ]
  exact h2

/-- From half-service `n₀` on, with a preparation that leaves the ledger as it is, the ledger after
half-service `n` changes by the legal atomic payments of half-service `n`. -/
theorem ledger_step (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V)
    (b₀ : Bank V B P) (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n₀ : ℕ) (hfix : ∀ n, n₀ ≤ n → ∀ b, N.ledger (prep n b) = N.ledger b) (n : ℕ)
    (hn : n₀ ≤ n) :
    N.Legal (N.ledger (N.history Q prio prep sched b₀ n)) (N.paysAt Q prio prep sched b₀ n)
      ∧ N.ledger (N.history Q prio prep sched b₀ (n + 1))
        = N.run (N.ledger (N.history Q prio prep sched b₀ n))
            (N.paysAt Q prio prep sched b₀ n) := by
  obtain ⟨h1, h2⟩ := N.ledger_serve Q prio prep lane first sched b₀ hR hsched hb₀ hprep n
  rw [hfix n hn] at h1 h2
  exact ⟨h1, h2⟩

/-- From half-service `n₀` on, the ledger after every later half-service is reached from the
ledger at the start of half-service `n₀` by one legal sequence of atomic payments. -/
theorem ledger_reach (prio : V → List (V × Fin 3)) (prep : ℕ → Bank V B P → Bank V B P)
    (lane : V → Bool) (first : Bool) (sched : ℕ → Bank V B P → List V × List V)
    (b₀ : Bank V B P) (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n₀ : ℕ) (hfix : ∀ n, n₀ ≤ n → ∀ b, N.ledger (prep n b) = N.ledger b) :
    ∀ j, ∃ L, N.Legal (N.ledger (N.history Q prio prep sched b₀ n₀)) L
      ∧ N.ledger (N.history Q prio prep sched b₀ (n₀ + j))
        = N.run (N.ledger (N.history Q prio prep sched b₀ n₀)) L := by
  intro j
  induction j with
  | zero => exact ⟨[], trivial, rfl⟩
  | succ j ih =>
    obtain ⟨L, hL, hr⟩ := ih
    obtain ⟨h1, h2⟩ := N.ledger_step Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀ hfix
      (n₀ + j) (Nat.le_add_right _ _)
    refine ⟨L ++ N.paysAt Q prio prep sched b₀ (n₀ + j), N.legal_append.2 ⟨hL, ?_⟩, ?_⟩
    · rw [← hr]
      exact h1
    · show N.ledger (N.history Q prio prep sched b₀ (n₀ + j + 1)) = _
      rw [N.run_append, ← hr, ← h2]

/-- **Two quiet half-services.**  If every register has a path of gateways to a collector, then
after half-service `n₀`, from which on the preparation leaves the ledger as it is, two successive
half-services make no payment. -/
theorem exists_quiet (hN : N.Drains) (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V B P → Bank V B P) (lane : V → Bool) (first : Bool)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n₀ : ℕ) (hfix : ∀ n, n₀ ≤ n → ∀ b, N.ledger (prep n b) = N.ledger b) :
    ∃ n, n₀ ≤ n ∧ N.paysAt Q prio prep sched b₀ n = []
      ∧ N.paysAt Q prio prep sched b₀ (n + 1) = [] := by
  obtain ⟨D, hD⟩ := N.exists_depth hN
  by_contra hcon
  have hno : ∀ n, n₀ ≤ n → N.paysAt Q prio prep sched b₀ n ≠ []
      ∨ N.paysAt Q prio prep sched b₀ (n + 1) ≠ [] := by
    intro n hn
    by_cases h1 : N.paysAt Q prio prep sched b₀ n = []
    · by_cases h2 : N.paysAt Q prio prep sched b₀ (n + 1) = []
      · exact (hcon ⟨n, hn, h1, h2⟩).elim
      · exact Or.inr h2
    · exact Or.inl h1
  have grow : ∀ j, ∃ L, N.Legal (N.ledger (N.history Q prio prep sched b₀ n₀)) L
      ∧ j ≤ L.length ∧ N.ledger (N.history Q prio prep sched b₀ (n₀ + 2 * j))
        = N.run (N.ledger (N.history Q prio prep sched b₀ n₀)) L := by
    intro j
    induction j with
    | zero => exact ⟨[], trivial, le_refl 0, rfl⟩
    | succ j ih =>
      obtain ⟨L, hL, hlen, hr⟩ := ih
      obtain ⟨a1, a2⟩ := N.ledger_step Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀
        hfix (n₀ + 2 * j) (Nat.le_add_right _ _)
      obtain ⟨c1, c2⟩ := N.ledger_step Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀
        hfix (n₀ + 2 * j + 1) (by omega)
      refine ⟨L ++ (N.paysAt Q prio prep sched b₀ (n₀ + 2 * j)
        ++ N.paysAt Q prio prep sched b₀ (n₀ + 2 * j + 1)), ?_, ?_, ?_⟩
      · refine N.legal_append.2 ⟨hL, ?_⟩
        rw [← hr]
        refine N.legal_append.2 ⟨a1, ?_⟩
        rw [← a2]
        exact c1
      · rw [List.length_append, List.length_append]
        rcases hno (n₀ + 2 * j) (Nat.le_add_right _ _) with h | h
        · have := one_le_length h
          omega
        · have := one_le_length h
          omega
      · have e : n₀ + 2 * (j + 1) = n₀ + 2 * j + 1 + 1 := by omega
        rw [e, c2, a2, hr, N.run_append, N.run_append]
  obtain ⟨L, hL, hlen, -⟩ := grow
    (Fintype.card V * payBound (N.ledger (N.history Q prio prep sched b₀ n₀)).total D + 1)
  have := N.legal_length_le_bound hD hL
  omega

/-- **The service ends.**  If every register has a path of gateways to a collector, the lane rule
holds, no unit is in flight at the start, the preparation puts no unit into an empty slot and
leaves the ledger as it is from half-service `n₀` on, then after `n₀` two successive half-services
make no payment.  After them the ledger is the final state of a complete sequence of atomic
payments from the ledger at `n₀`, no register holds more than one unit, and every register that
held a unit at the start of half-service `n₀` holds exactly one. -/
theorem service_ends (hN : N.Drains) (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V B P → Bank V B P) (lane : V → Bool) (first : Bool)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n₀ : ℕ) (hfix : ∀ n, n₀ ≤ n → ∀ b, N.ledger (prep n b) = N.ledger b) :
    ∃ n, n₀ ≤ n ∧ N.paysAt Q prio prep sched b₀ n = []
      ∧ N.paysAt Q prio prep sched b₀ (n + 1) = []
      ∧ (∃ L, N.Complete (N.ledger (N.history Q prio prep sched b₀ n₀)) L
          ∧ N.ledger (N.history Q prio prep sched b₀ (n + 2))
            = N.run (N.ledger (N.history Q prio prep sched b₀ n₀)) L)
      ∧ ∀ x, ((N.history Q prio prep sched b₀ (n + 2)).regs x).stock ≤ 1
        ∧ (1 ≤ ((N.history Q prio prep sched b₀ n₀).regs x).stock →
            ((N.history Q prio prep sched b₀ (n + 2)).regs x).stock = 1) := by
  obtain ⟨n, hn, q1, q2⟩ :=
    N.exists_quiet Q hN prio prep lane first sched b₀ hR hsched hb₀ hprep n₀ hfix
  have hm := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep
  obtain ⟨-, e1⟩ := N.ledger_step Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀ hfix
    n hn
  obtain ⟨-, e2⟩ := N.ledger_step Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀ hfix
    (n + 1) (by omega)
  rw [q1, run_nil] at e1
  rw [q2, run_nil] at e2
  have e12 : N.ledger (N.history Q prio prep sched b₀ (n + 2))
      = N.ledger (N.history Q prio prep sched b₀ n) := e2.trans e1
  have hbool : ∀ a c : Bool, a = c ∨ a = !c := by decide
  have settle : ∀ x, (N.ledger (N.history Q prio prep sched b₀ (n + 2))).stock x ≤ 1 := by
    intro x
    rcases hbool (lane x) (laneAt first n) with hx | hx
    · have hmem : x ∈ (sched n (prep n (N.history Q prio prep sched b₀ n))).1 :=
        ((hsched n _).1.2 x).2 hx
      have h1 := stock_le_one_of_issuePays_nil q1 x hmem
      have h2 : (N.ledger (prep n (N.history Q prio prep sched b₀ n))).stock x ≤ 1 := by
        rw [N.ledger_stock_eq (fun u k => hprep n _ u k (hm n u k))]
        exact h1
      rw [hfix n hn] at h2
      rw [e12]
      exact h2
    · have hx' : lane x = laneAt first (n + 1) := by rw [laneAt_succ]; exact hx
      have hmem : x ∈ (sched (n + 1) (prep (n + 1) (N.history Q prio prep sched b₀ (n + 1)))).1 :=
        ((hsched (n + 1) _).1.2 x).2 hx'
      have h1 := stock_le_one_of_issuePays_nil q2 x hmem
      have h2 : (N.ledger (prep (n + 1) (N.history Q prio prep sched b₀ (n + 1)))).stock x ≤ 1 := by
        rw [N.ledger_stock_eq (fun u k => hprep (n + 1) _ u k (hm (n + 1) u k))]
        exact h1
      rw [hfix (n + 1) (by omega)] at h2
      have e2' : N.ledger (N.history Q prio prep sched b₀ (n + 2))
          = N.ledger (N.history Q prio prep sched b₀ (n + 1)) := e2
      rw [e2']
      exact h2
  obtain ⟨L, hL, hr⟩ := N.ledger_reach Q prio prep lane first sched b₀ hR hsched hb₀ hprep n₀
    hfix (n + 2 - n₀)
  have e3 : n₀ + (n + 2 - n₀) = n + 2 := by omega
  rw [e3] at hr
  refine ⟨n, hn, q1, q2, ⟨L, ⟨hL, ?_⟩, hr⟩, fun x => ⟨?_, fun h1 => ?_⟩⟩
  · rw [← hr]
    exact settle
  · have h := settle x
    rwa [N.ledger_stock_eq (hm (n + 2))] at h
  · have h3 : 1 ≤ (N.ledger (N.history Q prio prep sched b₀ n₀)).stock x := by
      rw [N.ledger_stock_eq (hm n₀)]
      exact h1
    have h4 := N.one_le_stock_run hL h3
    rw [← hr, N.ledger_stock_eq (hm (n + 2))] at h4
    have h5 := settle x
    rw [N.ledger_stock_eq (hm (n + 2))] at h5
    omega

/-- **A unit is kept through the service.**  Under the lane rule, with no unit in flight at the
start and a preparation that puts no unit into an empty slot and takes the last unit of no
register, a register that holds a unit at the start holds at least one at the start of every
half-service. -/
theorem one_le_stock_history (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V B P → Bank V B P) (lane : V → Bool) (first : Bool)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V B P) u k, b.mail u k = none → (prep n b).mail u k = none)
    (hkeep : ∀ n (b : Bank V B P) x, 1 ≤ (b.regs x).stock → 1 ≤ ((prep n b).regs x).stock)
    {x : V} (hx : 1 ≤ (b₀.regs x).stock) :
    ∀ n, 1 ≤ ((N.history Q prio prep sched b₀ n).regs x).stock := by
  have hm := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep
  intro n
  induction n with
  | zero => exact hx
  | succ n ih =>
    obtain ⟨h1, h2⟩ := N.ledger_serve Q prio prep lane first sched b₀ hR hsched hb₀ hprep n
    have hp : ∀ u k, (prep n (N.history Q prio prep sched b₀ n)).mail u k = none :=
      fun u k => hprep n _ u k (hm n u k)
    have h3 : 1 ≤ (N.ledger (prep n (N.history Q prio prep sched b₀ n))).stock x := by
      rw [N.ledger_stock_eq hp]
      exact hkeep n _ x ih
    have h4 := N.one_le_stock_run h1 h3
    rw [← h2, N.ledger_stock_eq (hm (n + 1))] at h4
    exact h4

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.ledger_payBank
#print axioms OPH.PayRule.Network.ledger_receive
#print axioms OPH.PayRule.Network.total_payBank
#print axioms OPH.PayRule.Network.half_ledger
#print axioms OPH.PayRule.Network.mail_history
#print axioms OPH.PayRule.Network.exists_quiet
#print axioms OPH.PayRule.Network.service_ends
#print axioms OPH.PayRule.Network.one_le_stock_history
