import ObserverPatchHolography.PayRule.Service
import ObserverPatchHolography.PayRule.Labels
import ObserverPatchHolography.PayRule.Priority
import Mathlib.Util.AssertNoSorry

/-!
# The repair law: the balance on a region

WHAT IS READ.  The network, the states, the legal payments and the works with grants of
`ObserverPatchHolography.PayRule.Settlement`: every register holds a stock, a hand and its counts of
payments through each of its three gateways, and the collectors keep a count.  A payment is one
step there: the payer's debit and the receiver's credit name one contact, and no unit is in flight.
A region is a finite set `B` of registers (`B : Finset V`).  A gateway leads into `B`
(`intoRegion`) when it leads to a register of `B`, and out of `B` (`outOfRegion`) when it leads to
a register outside `B` or to a collector.

WHAT IS ASSUMED.  For one payment: the payer holds at least one unit.  For runs: legal sequences
(`Network.Legal`) and legal works with grants (`Network.LegalWork`).  For the reading from the
counts of the gateways: finitely many registers.  For the service: the lane rule
(`Network.LaneRule`), a schedule of the lane rule (`LaneSchedule`), no unit in flight at the start
and a preparation that puts no unit into an empty slot, as in `Network.ledger_serve`.

WHAT IS PROVED.
* `Network.stockOn_pay`: one payment changes the stock of the region by the unit that enters it from
  a register outside, less the unit that leaves it for a register outside or a collector.
* `Network.stockOn_run`, `Network.stockOn_work`, `Network.balance_work`: over every legal run, and
  over every legal work of payments and grants, the stock of the region at the end minus the stock
  at the start is the sum of the units paid into the region from registers outside it, less the sum
  of the units paid from the region to registers outside it or to collectors, plus the units
  granted into the region.
* `Network.paidInto_work`, `Network.paidOutOf_work`, `Network.balance_books`: the two sums are read
  from the payment counts of the gateways: the payments recorded on the gateways of registers outside
  the region that lead into it, and the payments recorded on the gateways of registers of the region
  that lead out of it.
* `Network.balance_half`: under the lane rule the same balance holds for the bank across every
  half-service, from the bank that the preparation leaves to the bank after the receipt, read from
  the stocks and the payment counts of the bank.

The balance counts units.  It carries no electric calibration and no response to a probe.  A
position in a sequence of payments and a half-service are work indices.  They are no time of any
observer.
-/

namespace OPH.PayRule

variable {V : Type*} [DecidableEq V]

/-! ## Gateways into and out of a region -/

/-- One when the gateway leads to a register of the region `B`; zero when it leads to a register
outside `B` or to a collector (`none`). -/
def intoRegion (B : Finset V) : Option V → ℕ
  | none => 0
  | some x => if x ∈ B then 1 else 0

/-- One when the gateway leads to a register outside the region `B` or to a collector (`none`);
zero when it leads to a register of `B`. -/
def outOfRegion (B : Finset V) : Option V → ℕ
  | none => 1
  | some x => if x ∈ B then 0 else 1

/-- Every gateway leads either into the region or out of it. -/
theorem intoRegion_add_outOfRegion (B : Finset V) (o : Option V) :
    intoRegion B o + outOfRegion B o = 1 := by
  cases o with
  | none => rfl
  | some x =>
    by_cases hx : x ∈ B
    · simp [intoRegion, outOfRegion, hx]
    · simp [intoRegion, outOfRegion, hx]

/-- Of the registers of the region, the one behind a gateway is counted once, if the gateway leads
into the region. -/
theorem sum_near_eq (B : Finset V) (o : Option V) :
    ∑ x ∈ B, (if o = some x then 1 else 0) = intoRegion B o := by
  cases o with
  | none => simp [intoRegion]
  | some y =>
    simp only [Option.some.injEq, intoRegion]
    exact Finset.sum_ite_eq B y (fun _ => 1)

/-- Taking one unit from a register that holds one lowers the sum over the region by one when the
register lies in the region, and leaves it otherwise. -/
theorem sum_take_one (B : Finset V) (f : V → ℕ) {h : V} (hh : 1 ≤ f h) :
    ∑ x ∈ B, (if x = h then f x - 1 else f x) + (if h ∈ B then 1 else 0) = ∑ x ∈ B, f x := by
  by_cases hB : h ∈ B
  · rw [if_pos hB, ← Finset.add_sum_erase B _ hB, ← Finset.add_sum_erase B f hB, if_pos rfl]
    have e : ∑ x ∈ B.erase h, (if x = h then f x - 1 else f x) = ∑ x ∈ B.erase h, f x :=
      Finset.sum_congr rfl (fun x hx => if_neg (Finset.ne_of_mem_erase hx))
    rw [e]
    omega
  · rw [if_neg hB, Nat.add_zero]
    exact Finset.sum_congr rfl (fun x hx => if_neg (fun (e : x = h) => hB (e ▸ hx)))

/-- The units that the registers of the region `B` hold together. -/
def State.stockOn (s : State V) (B : Finset V) : ℕ := ∑ x ∈ B, s.stock x

omit [DecidableEq V] in
/-- A grant adds to the stock of the region the units it grants to registers of the region. -/
theorem State.stockOn_addStock (s : State V) (g : V → ℕ) (B : Finset V) :
    (s.addStock g).stockOn B = s.stockOn B + ∑ x ∈ B, g x := by
  show ∑ x ∈ B, (s.stock x + g x) = ∑ x ∈ B, s.stock x + ∑ x ∈ B, g x
  exact Finset.sum_add_distrib

namespace Network

variable (N : Network V)

/-! ## One payment -/

/-- The units that the payment of `h` from the state `s` brings into the region `B` from outside:
one if `h` lies outside `B` and the gateway its hand shows leads into `B`. -/
def enterStep (B : Finset V) (s : State V) (h : V) : ℕ :=
  if h ∈ B then 0 else intoRegion B (N.near h (s.hand h))

/-- The units that the payment of `h` from the state `s` takes out of the region `B`: one if `h`
lies in `B` and the gateway its hand shows leads to a register outside `B` or to a collector. -/
def leaveStep (B : Finset V) (s : State V) (h : V) : ℕ :=
  if h ∈ B then outOfRegion B (N.near h (s.hand h)) else 0

/-- **The balance of one payment.**  When the payer holds at least one unit, the stock of the region
after the payment, plus the unit that left it, is the stock before, plus the unit that entered it.
A payment between two registers of the region, or between two registers outside it, leaves the
stock of the region as it is. -/
theorem stockOn_pay (B : Finset V) (s : State V) {h : V} (hh : 1 ≤ s.stock h) :
    (N.pay s h).stockOn B + N.leaveStep B s h = s.stockOn B + N.enterStep B s h := by
  have h1 := sum_take_one B s.stock hh
  have h3 := intoRegion_add_outOfRegion B (N.near h (s.hand h))
  have e : (N.pay s h).stockOn B = ∑ x ∈ B, (if x = h then s.stock x - 1 else s.stock x)
      + intoRegion B (N.near h (s.hand h)) := by
    rw [← sum_near_eq B (N.near h (s.hand h)), ← Finset.sum_add_distrib]
    rfl
  have e' : s.stockOn B = ∑ x ∈ B, s.stock x := rfl
  rw [e, e']
  unfold enterStep leaveStep
  by_cases hB : h ∈ B
  · rw [if_pos hB] at h1
    rw [if_pos hB, if_pos hB]
    omega
  · rw [if_neg hB] at h1
    rw [if_neg hB, if_neg hB]
    omega

/-! ## Runs of payments -/

/-- The units that the payments of the list `l` from the state `s` bring into the region `B` from
registers outside it. -/
def enterRun (B : Finset V) : State V → List V → ℕ
  | _, [] => 0
  | s, h :: l => N.enterStep B s h + enterRun B (N.pay s h) l

/-- The units that the payments of the list `l` from the state `s` take out of the region `B`, to
registers outside it or to collectors. -/
def leaveRun (B : Finset V) : State V → List V → ℕ
  | _, [] => 0
  | s, h :: l => N.leaveStep B s h + leaveRun B (N.pay s h) l

/-- **The balance of a legal run.**  The stock of the region at the end of a legal sequence of
payments, plus the units that left it, is the stock at the start, plus the units that entered it
from registers outside. -/
theorem stockOn_run (B : Finset V) {s : State V} {l : List V} (hl : N.Legal s l) :
    (N.run s l).stockOn B + N.leaveRun B s l = s.stockOn B + N.enterRun B s l := by
  induction l generalizing s with
  | nil => rfl
  | cons h l ih =>
    have h1 := N.stockOn_pay B s (Nat.le_of_lt hl.1)
    have h2 := ih hl.2
    show (N.run (N.pay s h) l).stockOn B + (N.leaveStep B s h + N.leaveRun B (N.pay s h) l)
      = s.stockOn B + (N.enterStep B s h + N.enterRun B (N.pay s h) l)
    omega

/-! ## Works of payments and grants -/

/-- The units that the payments of the work `w` from the state `s` bring into the region `B` from
registers outside it.  A grant brings in no payment. -/
def enterWork (B : Finset V) : State V → List (Action V) → ℕ
  | _, [] => 0
  | s, .pay h :: w => N.enterStep B s h + enterWork B (N.pay s h) w
  | s, .grant x n :: w => enterWork B (s.addStock (fun y => if y = x then n else 0)) w

/-- The units that the payments of the work `w` from the state `s` take out of the region `B`, to
registers outside it or to collectors. -/
def leaveWork (B : Finset V) : State V → List (Action V) → ℕ
  | _, [] => 0
  | s, .pay h :: w => N.leaveStep B s h + leaveWork B (N.pay s h) w
  | s, .grant x n :: w => leaveWork B (s.addStock (fun y => if y = x then n else 0)) w

/-- The units that the grants of the work `w` give to one register, summed over the region `B`, split
at the first piece of work. -/
theorem sum_granted_grant (B : Finset V) (x : V) (n : ℕ) (w : List (Action V)) :
    ∑ y ∈ B, granted (Action.grant x n :: w) y
      = ∑ y ∈ B, (if y = x then n else 0) + ∑ y ∈ B, granted w y := by
  show ∑ y ∈ B, ((if y = x then n else 0) + granted w y) = _
  exact Finset.sum_add_distrib

/-- **The balance on a region.**  Over every legal work of payments and grants, the stock of the
region at the end, plus the units paid from the region to registers outside it or to collectors, is
the stock at the start, plus the units paid into the region from registers outside it, plus the
units granted to registers of the region. -/
theorem stockOn_work (B : Finset V) {s : State V} {w : List (Action V)} (hw : N.LegalWork s w) :
    (N.work s w).stockOn B + N.leaveWork B s w
      = s.stockOn B + N.enterWork B s w + ∑ x ∈ B, granted w x := by
  induction w generalizing s with
  | nil =>
    show s.stockOn B + 0 = s.stockOn B + 0 + ∑ x ∈ B, (fun _ => 0) x
    simp
  | cons a w ih =>
    cases a with
    | pay h =>
      obtain ⟨hh, hw'⟩ := hw
      have h1 := N.stockOn_pay B s (Nat.le_of_lt hh)
      have h2 := ih hw'
      show (N.work (N.pay s h) w).stockOn B + (N.leaveStep B s h + N.leaveWork B (N.pay s h) w)
        = s.stockOn B + (N.enterStep B s h + N.enterWork B (N.pay s h) w)
          + ∑ x ∈ B, granted w x
      omega
    | grant x n =>
      have h2 := ih hw
      have h3 := State.stockOn_addStock s (fun y => if y = x then n else 0) B
      rw [sum_granted_grant]
      show (N.work (s.addStock (fun y => if y = x then n else 0)) w).stockOn B
          + N.leaveWork B (s.addStock (fun y => if y = x then n else 0)) w
        = s.stockOn B + N.enterWork B (s.addStock (fun y => if y = x then n else 0)) w
          + (∑ y ∈ B, (if y = x then n else 0) + ∑ y ∈ B, granted w y)
      omega

/-- **The balance on a region, as a change.**  Over every legal work of payments and grants, the
stock of the region at the end minus the stock at the start equals the units paid into the region
from registers outside it, less the units paid from the region to registers outside it or to
collectors, plus the units granted into the region. -/
theorem balance_work (B : Finset V) {s : State V} {w : List (Action V)} (hw : N.LegalWork s w) :
    ((N.work s w).stockOn B : ℤ) - s.stockOn B
      = (N.enterWork B s w : ℤ) - N.leaveWork B s w + ((∑ x ∈ B, granted w x : ℕ) : ℤ) := by
  have h := N.stockOn_work B hw
  omega

/-! ## The balance read from the payment counts -/

variable [Fintype V]

/-- The payments recorded on the gateways of registers outside the region `B` that lead into `B`. -/
def paidInto (B : Finset V) (s : State V) : ℕ :=
  ∑ h ∈ Bᶜ, ∑ k, intoRegion B (N.near h k) * s.sent h k

/-- The payments recorded on the gateways of registers of the region `B` that lead to registers
outside `B` or to collectors. -/
def paidOutOf (B : Finset V) (s : State V) : ℕ :=
  ∑ h ∈ B, ∑ k, outOfRegion B (N.near h k) * s.sent h k

omit [Fintype V] in
/-- A payment adds one to the count of the gateway its hand shows and changes no other count, so the
recorded sums over gateways change by the value of that gateway. -/
theorem sum_sent_pay (C : Finset V) (c : V → Fin 3 → ℕ) (s : State V) (h : V) :
    ∑ x ∈ C, ∑ k, c x k * (N.pay s h).sent x k
      = ∑ x ∈ C, ∑ k, c x k * s.sent x k + (if h ∈ C then c h (s.hand h) else 0) := by
  have e : ∀ x k, c x k * (N.pay s h).sent x k
      = c x k * s.sent x k + (if x = h then (if k = s.hand h then c x k else 0) else 0) := by
    intro x k
    rw [pay_sent]
    by_cases ex : x = h
    · by_cases ek : k = s.hand h
      · simp [ex, ek, mul_add]
      · simp [ex, ek]
    · simp [ex]
  simp only [e, Finset.sum_add_distrib]
  congr 1
  have e2 : ∀ x, ∑ k : Fin 3, (if x = h then (if k = s.hand h then c x k else 0) else 0)
      = if x = h then c x (s.hand h) else 0 := by
    intro x
    by_cases ex : x = h
    · simp [ex]
    · simp [ex]
  simp only [e2]
  exact Finset.sum_ite_eq' C h (fun x => c x (s.hand h))

/-- A payment adds to the payments recorded into the region the unit that it brings in. -/
theorem paidInto_pay (B : Finset V) (s : State V) (h : V) :
    N.paidInto B (N.pay s h) = N.paidInto B s + N.enterStep B s h := by
  unfold paidInto enterStep
  rw [N.sum_sent_pay Bᶜ (fun x k => intoRegion B (N.near x k)) s h]
  by_cases hB : h ∈ B
  · rw [if_neg (Finset.notMem_compl.mpr hB), if_pos hB]
  · rw [if_pos (Finset.mem_compl.mpr hB), if_neg hB]

omit [Fintype V] in
/-- A payment adds to the payments recorded out of the region the unit that it takes out. -/
theorem paidOutOf_pay (B : Finset V) (s : State V) (h : V) :
    N.paidOutOf B (N.pay s h) = N.paidOutOf B s + N.leaveStep B s h := by
  unfold paidOutOf leaveStep
  rw [N.sum_sent_pay B (fun x k => outOfRegion B (N.near x k)) s h]

omit [DecidableEq V] [Fintype V] in
/-- A grant changes no payment count. -/
theorem sent_addStock (s : State V) (g : V → ℕ) : (s.addStock g).sent = s.sent := rfl

/-- **The units that entered are read from the counts.**  Over every work of payments and grants,
the payments recorded on gateways from outside the region into it grow by the units that the work
brings into the region. -/
theorem paidInto_work (B : Finset V) (s : State V) (w : List (Action V)) :
    N.paidInto B (N.work s w) = N.paidInto B s + N.enterWork B s w := by
  induction w generalizing s with
  | nil => rfl
  | cons a w ih =>
    cases a with
    | pay h =>
      show N.paidInto B (N.work (N.pay s h) w)
        = N.paidInto B s + (N.enterStep B s h + N.enterWork B (N.pay s h) w)
      rw [ih, N.paidInto_pay]
      omega
    | grant x n =>
      show N.paidInto B (N.work (s.addStock (fun y => if y = x then n else 0)) w)
        = N.paidInto B s + N.enterWork B (s.addStock (fun y => if y = x then n else 0)) w
      rw [ih]
      rfl

omit [Fintype V] in
/-- **The units that left are read from the counts.**  Over every work of payments and grants, the
payments recorded on gateways from the region to registers outside it or to collectors grow by the
units that the work takes out of the region. -/
theorem paidOutOf_work (B : Finset V) (s : State V) (w : List (Action V)) :
    N.paidOutOf B (N.work s w) = N.paidOutOf B s + N.leaveWork B s w := by
  induction w generalizing s with
  | nil => rfl
  | cons a w ih =>
    cases a with
    | pay h =>
      show N.paidOutOf B (N.work (N.pay s h) w)
        = N.paidOutOf B s + (N.leaveStep B s h + N.leaveWork B (N.pay s h) w)
      rw [ih, N.paidOutOf_pay]
      omega
    | grant x n =>
      show N.paidOutOf B (N.work (s.addStock (fun y => if y = x then n else 0)) w)
        = N.paidOutOf B s + N.leaveWork B (s.addStock (fun y => if y = x then n else 0)) w
      rw [ih]
      rfl

/-- **The balance on a region, read from the books.**  Over every legal work of payments and grants
on finitely many registers, the stock of the region at the end minus the stock at the start equals
the growth of the payments recorded on gateways from outside the region into it, less the growth of
the payments recorded on gateways from the region to registers outside it or to collectors, plus the
units granted into the region. -/
theorem balance_books (B : Finset V) {s : State V} {w : List (Action V)}
    (hw : N.LegalWork s w) :
    ((N.work s w).stockOn B : ℤ) - s.stockOn B
      = ((N.paidInto B (N.work s w) : ℤ) - N.paidInto B s)
        - ((N.paidOutOf B (N.work s w) : ℤ) - N.paidOutOf B s)
        + ((∑ x ∈ B, granted w x : ℕ) : ℤ) := by
  have h1 := N.stockOn_work B hw
  have h2 := N.paidInto_work B s w
  have h3 := N.paidOutOf_work B s w
  omega

/-- Over every sequence of payments, the payments recorded on gateways from outside the region into
it grow by the units that the sequence brings into the region. -/
theorem paidInto_run (B : Finset V) (s : State V) (l : List V) :
    N.paidInto B (N.run s l) = N.paidInto B s + N.enterRun B s l := by
  induction l generalizing s with
  | nil => rfl
  | cons h l ih =>
    show N.paidInto B (N.run (N.pay s h) l)
      = N.paidInto B s + (N.enterStep B s h + N.enterRun B (N.pay s h) l)
    rw [ih, N.paidInto_pay]
    omega

omit [Fintype V] in
/-- Over every sequence of payments, the payments recorded on gateways from the region out of it grow
by the units that the sequence takes out of the region. -/
theorem paidOutOf_run (B : Finset V) (s : State V) (l : List V) :
    N.paidOutOf B (N.run s l) = N.paidOutOf B s + N.leaveRun B s l := by
  induction l generalizing s with
  | nil => rfl
  | cons h l ih =>
    show N.paidOutOf B (N.run (N.pay s h) l)
      = N.paidOutOf B s + (N.leaveStep B s h + N.leaveRun B (N.pay s h) l)
    rw [ih, N.paidOutOf_pay]
    omega

/-- **The balance of a legal run, read from the books.**  The same balance for a legal sequence of
payments with no grant. -/
theorem balance_run_books (B : Finset V) {s : State V} {l : List V} (hl : N.Legal s l) :
    ((N.run s l).stockOn B : ℤ) - s.stockOn B
      = ((N.paidInto B (N.run s l) : ℤ) - N.paidInto B s)
        - ((N.paidOutOf B (N.run s l) : ℤ) - N.paidOutOf B s) := by
  have h1 := N.stockOn_run B hl
  have h2 := N.paidInto_run B s l
  have h3 := N.paidOutOf_run B s l
  omega

/-! ## The balance across a half-service of the lane rule -/

/-- **The balance across a half-service.**  Under the lane rule, with no unit in flight at the start
and a preparation that puts no unit into an empty slot, the stock of a region in the bank after
half-service `n` minus its stock in the bank that the preparation of half-service `n` leaves equals
the growth of the payments recorded on gateways from outside the region into it, less the growth of
the payments recorded on gateways from the region out of it.  The stocks and counts are those of the
bank: between half-services no unit is in flight, so every debit of the half-service has met its
credit. -/
theorem balance_half {β π : Type*} (Q : Records V β π) (prio : V → List (V × Fin 3))
    (prep : ℕ → Bank V β π → Bank V β π) (lane : V → Bool) (first : Bool)
    (sched : ℕ → Bank V β π → List V × List V) (b₀ : Bank V β π) (hR : N.LaneRule prio lane)
    (hsched : LaneSchedule lane first sched) (hb₀ : ∀ u k, b₀.mail u k = none)
    (hprep : ∀ n (b : Bank V β π) u k, b.mail u k = none → (prep n b).mail u k = none)
    (n : ℕ) (B : Finset V) :
    ((N.history Q prio prep sched b₀ (n + 1)).counts.stockOn B : ℤ)
        - (prep n (N.history Q prio prep sched b₀ n)).counts.stockOn B
      = ((N.paidInto B (N.history Q prio prep sched b₀ (n + 1)).counts : ℤ)
          - N.paidInto B (prep n (N.history Q prio prep sched b₀ n)).counts)
        - ((N.paidOutOf B (N.history Q prio prep sched b₀ (n + 1)).counts : ℤ)
          - N.paidOutOf B (prep n (N.history Q prio prep sched b₀ n)).counts) := by
  have hm := N.mail_history Q prio prep lane first sched b₀ hR hsched hb₀ hprep
  obtain ⟨hl, he⟩ := N.ledger_serve Q prio prep lane first sched b₀ hR hsched hb₀ hprep n
  rw [N.ledger_eq_counts (fun u k => hprep n _ u k (hm n u k)),
    N.ledger_eq_counts (hm (n + 1))] at he
  rw [N.ledger_eq_counts (fun u k => hprep n _ u k (hm n u k))] at hl
  rw [he]
  exact N.balance_run_books B hl

end Network

end OPH.PayRule

assert_no_sorry OPH.PayRule.Network.stockOn_pay
assert_no_sorry OPH.PayRule.Network.stockOn_run
assert_no_sorry OPH.PayRule.Network.stockOn_work
assert_no_sorry OPH.PayRule.Network.balance_work
assert_no_sorry OPH.PayRule.Network.paidInto_work
assert_no_sorry OPH.PayRule.Network.paidOutOf_work
assert_no_sorry OPH.PayRule.Network.balance_books
assert_no_sorry OPH.PayRule.Network.balance_run_books
assert_no_sorry OPH.PayRule.Network.balance_half

#print axioms OPH.PayRule.Network.stockOn_pay
#print axioms OPH.PayRule.Network.stockOn_run
#print axioms OPH.PayRule.Network.stockOn_work
#print axioms OPH.PayRule.Network.balance_work
#print axioms OPH.PayRule.Network.balance_books
#print axioms OPH.PayRule.Network.balance_run_books
#print axioms OPH.PayRule.Network.balance_half
