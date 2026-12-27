import ObserverPatchHolography.PayRule.Settlement
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Order.WellFounded
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Choose

/-!
# The repair law: the payments end

WHAT IS READ.  The network, the states and the legal payments of
`ObserverPatchHolography.PayRule.Settlement`, on a finite set of registers.  A payment is one
step there: no unit is in flight.

WHAT IS ASSUMED.  Every register has a path of gateways to a collector (`Network.Drains`).
`Network.Within N d h` says that register `h` reaches a collector along at most `d + 1` gateways.
The hand of a register steps through its three gateways in the fixed cyclic order `0, 1, 2`, so
three successive payments of one register use every gateway once.  No fairness of the order of
work is assumed.

WHAT IS PROVED.

* `Network.total_run`: a legal sequence keeps the sum of the stocks and of the units collected.
  `Network.total_work`: with grants, that sum is the sum at the start plus the grants deposited.
* `Network.legal_count_le_payBound`: in every legal sequence from a state whose registers hold
  `S` units together, a register within `d` gateways of a collector pays at most `payBound S d`
  times, where `payBound S 0 = 3 S + 2` and `payBound S (d + 1) = 3 (payBound S d + S) + 2`
  (`payBound_closed`: `2 payBound S d + (3 S + 2) = (3 S + 2) 3 ^ (d + 1)`).
* `Network.legal_length_le_bound`: if every register is within `D` gateways of a collector, a
  legal sequence has at most `card V * payBound S D` payments.
  `Network.legalWork_payers_length_le`: the same bound holds for a work with grants, with `S` the
  stock at the start plus all grants of the work.
* `Network.wellFounded_step`, `Network.no_infinite_chain`: the relation of legal payments has no
  infinite chain.  `Network.exists_complete`: every state has a complete sequence.

HOW.  Three successive payments of a register next to a collector put one unit into the
collector, and the collector receives at most `S` units.  A register one gateway further from a
collector sends every third payment to a register that holds at most `S` units and pays at most
`payBound S d` times, so that register receives at most `payBound S d + S` units from it.

A count of payments is a work index.  It is no time of any observer.
-/

namespace OPH.PayRule

open Relation

variable {V : Type*} [DecidableEq V]

/-- The units that the registers hold together. -/
def State.total [Fintype V] (s : State V) : ℕ := ∑ x, s.stock x

/-- The payments that all registers have made together. -/
def State.paidAll [Fintype V] (s : State V) : ℕ := ∑ h, s.paid h

/-- The units that register `g` has held: its stock and the units it has paid. -/
def State.held (s : State V) (g : V) : ℕ := s.stock g + s.paid g

omit [DecidableEq V] in
/-- The payments of a register are the payments through its three gateways. -/
theorem State.paid_eq (s : State V) (h : V) :
    s.paid h = s.sent h 0 + s.sent h 1 + s.sent h 2 := Fin.sum_univ_three _

omit [DecidableEq V] in
/-- No register holds more units than all registers together. -/
theorem State.stock_le_total [Fintype V] (s : State V) (x : V) : s.stock x ≤ s.total :=
  Finset.single_le_sum (fun _ _ => Nat.zero_le _) (Finset.mem_univ x)

omit [DecidableEq V] in
/-- Granted units add to the units that the registers hold together. -/
theorem State.total_addStock [Fintype V] (s : State V) (g : V → ℕ) :
    (s.addStock g).total = s.total + ∑ x, g x := by
  show ∑ x, (s.stock x + g x) = ∑ x, s.stock x + ∑ x, g x
  exact Finset.sum_add_distrib

/-- The payment bound of a register within `d` gateways of a collector, when the registers hold
`S` units together. -/
def payBound (S : ℕ) : ℕ → ℕ
  | 0 => 3 * S + 2
  | d + 1 => 3 * (payBound S d + S) + 2

/-- The payment bound is at least its value next to a collector. -/
theorem le_payBound (S d : ℕ) : 3 * S + 2 ≤ payBound S d := by
  cases d with
  | zero => exact le_rfl
  | succ d =>
    show 3 * S + 2 ≤ 3 * (payBound S d + S) + 2
    omega

/-- The payment bound in closed form: `payBound S d = (3 S + 2) (3 ^ (d + 1) - 1) / 2`. -/
theorem payBound_closed (S d : ℕ) :
    2 * payBound S d + (3 * S + 2) = (3 * S + 2) * 3 ^ (d + 1) := by
  induction d with
  | zero =>
    show 2 * (3 * S + 2) + (3 * S + 2) = (3 * S + 2) * 3 ^ 1
    omega
  | succ d ih =>
    have e : (3 * S + 2) * 3 ^ (d + 1 + 1) = (3 * S + 2) * 3 ^ (d + 1) * 3 := by
      rw [pow_succ 3 (d + 1), Nat.mul_assoc]
    rw [e, ← ih]
    show 2 * (3 * (payBound S d + S) + 2) + (3 * S + 2) = (2 * payBound S d + (3 * S + 2)) * 3
    omega

/-- The counts `A` of the three gateways of a register, read against base counts `B`, follow a
hand that stands at `c`: since the base the gateways `c`, `c + 1`, `c + 2` were used in turn, so
their counts differ by at most one and gateway `c` is the next. -/
def Balanced (c : Fin 3) (A B : Fin 3 → ℕ) : Prop :=
  A c + B (c + 1) ≤ A (c + 1) + B c ∧ A (c + 1) + B (c + 2) ≤ A (c + 2) + B (c + 1)
    ∧ A (c + 2) + B c ≤ A c + B (c + 2) + 1

/-- Counts read against themselves follow every hand. -/
theorem balanced_refl (c : Fin 3) (A : Fin 3 → ℕ) : Balanced c A A :=
  ⟨le_of_eq (Nat.add_comm _ _), le_of_eq (Nat.add_comm _ _), by omega⟩

/-- A payment through the gateway of the hand keeps the counts balanced at the next gateway. -/
theorem Balanced.step {c : Fin 3} {A B : Fin 3 → ℕ} (h : Balanced c A B) :
    Balanced (c + 1) (fun k => A k + if k = c then 1 else 0) B := by
  obtain ⟨h1, h2, h3⟩ := h
  unfold Balanced
  fin_cases c <;> simp at h1 h2 h3 ⊢ <;> omega

/-- Of the payments of a register since the base, at least every third went through each
gateway. -/
theorem Balanced.sum_le {c : Fin 3} {A B : Fin 3 → ℕ} (h : Balanced c A B) (k : Fin 3) :
    A 0 + A 1 + A 2 + 3 * B k ≤ B 0 + B 1 + B 2 + 3 * A k + 2 := by
  obtain ⟨h1, h2, h3⟩ := h
  fin_cases c <;> fin_cases k <;> simp at h1 h2 h3 ⊢ <;> omega

/-- Lowering one positive value of a function by one lowers its sum by one. -/
theorem sum_dec [Fintype V] (f : V → ℕ) (p : V) (hp : 1 ≤ f p) :
    ∑ x, (if x = p then f x - 1 else f x) + 1 = ∑ x, f x := by
  rw [← Finset.add_sum_erase Finset.univ (fun x => if x = p then f x - 1 else f x)
      (Finset.mem_univ p), ← Finset.add_sum_erase Finset.univ f (Finset.mem_univ p)]
  have h : ∑ x ∈ Finset.univ.erase p, (if x = p then f x - 1 else f x)
      = ∑ x ∈ Finset.univ.erase p, f x :=
    Finset.sum_congr rfl (fun x hx => if_neg (Finset.ne_of_mem_erase hx))
  rw [h, if_pos rfl]
  omega

namespace Network

/-- Register `h` reaches a collector along at most `d + 1` gateways. -/
inductive Within (N : Network V) : ℕ → V → Prop
  | exit {h : V} {k : Fin 3} (d : ℕ) (hk : N.near h k = none) : Within N d h
  | next {h v : V} {k : Fin 3} {d : ℕ} (hk : N.near h k = some v) (hv : Within N d v) :
      Within N (d + 1) h

/-- Every register has a path of gateways to a collector. -/
def Drains (N : Network V) : Prop := ∀ h, ∃ d, N.Within d h

variable (N : Network V)

omit [DecidableEq V] in
/-- A register within `d` gateways of a collector is within every larger number of gateways. -/
theorem within_mono {d d' : ℕ} {h : V} (hw : N.Within d h) (hdd : d ≤ d') : N.Within d' h := by
  induction hw generalizing d' with
  | @exit h k d hk => exact Within.exit d' hk
  | @next h v k d hk hv ih =>
    obtain ⟨e, rfl⟩ : ∃ e, d' = e + 1 := ⟨d' - 1, by omega⟩
    exact Within.next hk (ih (by omega))

omit [DecidableEq V] in
/-- On a finite set of registers that drains, one depth serves every register. -/
theorem exists_depth [Fintype V] (hN : N.Drains) : ∃ D, ∀ h, N.Within D h := by
  choose d hd using hN
  exact ⟨Finset.univ.sup d, fun h => N.within_mono (hd h) (Finset.le_sup (Finset.mem_univ h))⟩

/-! ## What one payment does to the counts -/

/-- A payment moves the hand of the payer to the next gateway. -/
theorem pay_hand_self (s : State V) (p : V) : (N.pay s p).hand p = s.hand p + 1 := by
  rw [pay_hand, if_pos rfl]

/-- A payment raises the count of the gateway that the hand of the payer shows. -/
theorem pay_sent_self (s : State V) (p : V) :
    (N.pay s p).sent p = fun k => s.sent p k + if k = s.hand p then 1 else 0 := by
  funext k
  rw [pay_sent, if_pos rfl]

/-- A payment leaves the counts of every other register as they are. -/
theorem pay_sent_of_ne (s : State V) {p x : V} (hx : x ≠ p) : (N.pay s p).sent x = s.sent x := by
  funext k
  rw [pay_sent, if_neg hx, Nat.add_zero]

/-- A legal payment keeps the sum of the stocks and of the units collected. -/
theorem total_pay [Fintype V] (s : State V) {p : V} (hp : 1 ≤ s.stock p) :
    (N.pay s p).total + (N.pay s p).collected = s.total + s.collected := by
  have h1 := sum_dec s.stock p hp
  have h2 : ∑ x, (if N.near p (s.hand p) = some x then 1 else 0)
      + (if N.near p (s.hand p) = none then 1 else 0) = 1 := by
    cases N.near p (s.hand p) with
    | none => simp
    | some v => simp
  simp only [State.total, pay_stock, pay_collected, Finset.sum_add_distrib]
  omega

/-- A legal payment adds one to the units that its receiver has held and changes the units that
no other register has held. -/
theorem held_pay (s : State V) {p : V} (hp : 1 ≤ s.stock p) (g : V) :
    (N.pay s p).held g = s.held g + if N.near p (s.hand p) = some g then 1 else 0 := by
  unfold State.held
  rw [pay_stock, paid_pay]
  by_cases e : g = p
  · have hg : 1 ≤ s.stock g := by rw [e]; exact hp
    rw [if_pos e, if_pos e]
    omega
  · rw [if_neg e, if_neg e]
    omega

/-- One payment adds one to the payments of all registers together. -/
theorem paidAll_pay [Fintype V] (s : State V) (p : V) :
    (N.pay s p).paidAll = s.paidAll + 1 := by
  simp [State.paidAll, paid_pay, Finset.sum_add_distrib]

/-- A sequence of payments adds its length to the payments of all registers together. -/
theorem paidAll_run [Fintype V] (s : State V) (l : List V) :
    (N.run s l).paidAll = s.paidAll + l.length := by
  induction l generalizing s with
  | nil => rfl
  | cons h l ih =>
    rw [run_cons, ih, paidAll_pay, List.length_cons]
    omega

/-! ## The counts of a reached state -/

/-- The counts of a state `t`, read against the state `s` from which legal payments reach it. -/
structure Tracks [Fintype V] (N : Network V) (s t : State V) : Prop where
  /-- The stocks and the units collected add up to the same sum. -/
  total : t.total + t.collected = s.total + s.collected
  /-- The collectors give nothing back. -/
  coll : s.collected ≤ t.collected
  /-- The gateway counts of every register follow its hand. -/
  balanced : ∀ h, Balanced (t.hand h) (t.sent h) (s.sent h)
  /-- Every payment through a gateway to a collector is a unit collected. -/
  exit : ∀ h k, N.near h k = none → t.sent h k + s.collected ≤ s.sent h k + t.collected
  /-- Every payment through a gateway to a register is a unit that the register has held. -/
  flow : ∀ h k g, N.near h k = some g → t.sent h k + s.held g ≤ s.sent h k + t.held g

omit [DecidableEq V] in
/-- A state reached by no payment satisfies the counts read against itself. -/
theorem tracks_refl [Fintype V] (s : State V) : Tracks N s s :=
  ⟨rfl, le_rfl, fun _ => balanced_refl _ _, fun _ _ _ => le_rfl, fun _ _ _ _ => le_rfl⟩

/-- A legal payment keeps the counts read against the starting state. -/
theorem tracks_pay [Fintype V] {s t : State V} (T : Tracks N s t) {p : V}
    (hp : 1 < t.stock p) : Tracks N s (N.pay t p) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [N.total_pay t (Nat.le_of_lt hp)]
    exact T.total
  · rw [pay_collected]
    exact le_trans T.coll (Nat.le_add_right _ _)
  · intro h
    by_cases e : h = p
    · rw [e, N.pay_hand_self, N.pay_sent_self]
      exact (T.balanced p).step
    · rw [N.pay_hand_of_ne t e, N.pay_sent_of_ne t e]
      exact T.balanced h
  · intro h k hk
    have h0 := T.exit h k hk
    rw [pay_sent, pay_collected]
    by_cases e : h = p
    · by_cases e' : k = t.hand p
      · have hn : N.near p (t.hand p) = none := by rw [← e', ← e]; exact hk
        rw [if_pos e, if_pos e', if_pos hn]
        omega
      · rw [if_pos e, if_neg e']
        omega
    · rw [if_neg e]
      omega
  · intro h k g hk
    have h0 := T.flow h k g hk
    rw [pay_sent, N.held_pay t (Nat.le_of_lt hp)]
    by_cases e : h = p
    · by_cases e' : k = t.hand p
      · have hn : N.near p (t.hand p) = some g := by rw [← e', ← e]; exact hk
        rw [if_pos e, if_pos e', if_pos hn]
        omega
      · rw [if_pos e, if_neg e']
        omega
    · rw [if_neg e]
      omega

/-- Every state reached by legal payments satisfies the counts read against the starting state. -/
theorem tracks_of_reaches [Fintype V] {s t : State V} (h : ReflTransGen N.Step s t) :
    Tracks N s t := by
  induction h with
  | refl => exact N.tracks_refl s
  | tail _ hbc ih =>
    obtain ⟨p, hp, rfl⟩ := hbc
    exact N.tracks_pay ih hp

/-- **Units are kept.**  A legal sequence keeps the sum of the stocks and of the units
collected. -/
theorem total_run [Fintype V] {s : State V} {l : List V} (hl : N.Legal s l) :
    (N.run s l).total + (N.run s l).collected = s.total + s.collected :=
  (N.tracks_of_reaches (N.legal_reaches hl)).total

/-- **Units are kept, with grants.**  After a legal work with grants the stocks and the units
collected add up to their sum at the start plus the grants deposited. -/
theorem total_work [Fintype V] {s : State V} {w : List (Action V)} (hw : N.LegalWork s w) :
    (N.work s w).total + (N.work s w).collected
      = s.total + s.collected + ∑ x, granted w x := by
  obtain ⟨h1, h2⟩ := N.work_eq_run_granted hw
  have h := N.total_run h1
  rw [h2, State.total_addStock] at h
  have e : (s.addStock (granted w)).collected = s.collected := rfl
  rw [e] at h
  omega

/-! ## The bound -/

/-- **A register near a collector pays boundedly often.**  From a state whose registers hold
`S = s.total` units together, legal payments raise the payment count of a register within `d`
gateways of a collector by at most `payBound S d`. -/
theorem paid_le_of_within [Fintype V] {s : State V} {d : ℕ} {h : V} (hw : N.Within d h) :
    ∀ {t : State V}, ReflTransGen N.Step s t → t.paid h ≤ s.paid h + payBound s.total d := by
  induction hw with
  | @exit h k d hk =>
    intro t ht
    have T := N.tracks_of_reaches ht
    have h1 := (T.balanced h).sum_le k
    have h2 := T.exit h k hk
    have h3 := T.total
    have h4 := le_payBound s.total d
    rw [State.paid_eq t h, State.paid_eq s h]
    omega
  | @next h v k d hk hv ih =>
    intro t ht
    have T := N.tracks_of_reaches ht
    have h1 := (T.balanced h).sum_le k
    have h2 := T.flow h k v hk
    have h3 := T.total
    have h4 := T.coll
    have h5 := ih ht
    have h6 := t.stock_le_total v
    unfold State.held at h2
    rw [State.paid_eq t h, State.paid_eq s h]
    show _ ≤ _ + (3 * (payBound s.total d + s.total) + 2)
    omega

/-- **The payments of one register are bounded.**  In a legal sequence from `s` a register within
`d` gateways of a collector pays at most `payBound s.total d` times. -/
theorem legal_count_le_payBound [Fintype V] {d : ℕ} {h : V} (hw : N.Within d h) {s : State V}
    {l : List V} (hl : N.Legal s l) : l.count h ≤ payBound s.total d := by
  have h1 := N.paid_le_of_within hw (N.legal_reaches hl)
  rw [paid_run] at h1
  omega

/-- **All payments are bounded.**  If every register is within `D` gateways of a collector, legal
payments from `s` add at most `card V * payBound s.total D` payments to the payments of all
registers together. -/
theorem paidAll_le [Fintype V] {D : ℕ} (hD : ∀ h, N.Within D h) {s t : State V}
    (ht : ReflTransGen N.Step s t) :
    t.paidAll ≤ s.paidAll + Fintype.card V * payBound s.total D := by
  unfold State.paidAll
  calc ∑ h, t.paid h ≤ ∑ h, (s.paid h + payBound s.total D) :=
        Finset.sum_le_sum (fun h _ => N.paid_le_of_within (hD h) ht)
    _ = ∑ h, s.paid h + Fintype.card V * payBound s.total D := by
        rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, smul_eq_mul]

/-- **The payments end: a bound on every legal sequence.**  If every register is within `D`
gateways of a collector, a legal sequence from `s` has at most `card V * payBound s.total D`
payments. -/
theorem legal_length_le_bound [Fintype V] {D : ℕ} (hD : ∀ h, N.Within D h) {s : State V}
    {l : List V} (hl : N.Legal s l) : l.length ≤ Fintype.card V * payBound s.total D := by
  have h1 := N.paidAll_le hD (N.legal_reaches hl)
  rw [paidAll_run] at h1
  omega

/-- **The payments end, with grants.**  A legal work with grants has at most
`card V * payBound S D` payments, where `S` is the stock at the start plus every grant of the
work. -/
theorem legalWork_payers_length_le [Fintype V] {D : ℕ} (hD : ∀ h, N.Within D h) {s : State V}
    {w : List (Action V)} (hw : N.LegalWork s w) :
    (payers w).length ≤ Fintype.card V * payBound (s.total + ∑ x, granted w x) D := by
  have h := N.legal_length_le_bound hD (N.work_eq_run_granted hw).1
  rwa [State.total_addStock] at h

/-! ## No infinite chain of legal payments -/

/-- A state from which every reached state has at most `B` payments in all starts no infinite chain
of legal payments. -/
theorem acc_of_bound [Fintype V] (s : State V) (B : ℕ)
    (hB : ∀ t, ReflTransGen N.Step s t → t.paidAll ≤ B) : Acc (flip N.Step) s := by
  have key : ∀ n : ℕ, ∀ t : State V, ReflTransGen N.Step s t → B - t.paidAll ≤ n →
      Acc (flip N.Step) t := by
    intro n
    induction n with
    | zero =>
      intro t ht hn
      refine Acc.intro t fun t' htt' => ?_
      obtain ⟨p, hp, rfl⟩ := (htt' : N.Step t t')
      have h1 := hB _ (ht.tail ⟨p, hp, rfl⟩)
      rw [paidAll_pay] at h1
      exfalso
      omega
    | succ n ih =>
      intro t ht hn
      refine Acc.intro t fun t' htt' => ?_
      obtain ⟨p, hp, rfl⟩ := (htt' : N.Step t t')
      have h1 := hB _ (ht.tail ⟨p, hp, rfl⟩)
      refine ih _ (ht.tail ⟨p, hp, rfl⟩) ?_
      rw [paidAll_pay] at h1 ⊢
      omega
  exact key _ s ReflTransGen.refl le_rfl

/-- **The payments end.**  If every register of a finite network has a path of gateways to a
collector, the relation of legal payments is well founded: no sequence of legal payments goes on
without end, whatever the order of work. -/
theorem wellFounded_step [Fintype V] (hN : N.Drains) : WellFounded (flip N.Step) := by
  obtain ⟨D, hD⟩ := N.exists_depth hN
  exact ⟨fun s => N.acc_of_bound s _ (fun _ ht => N.paidAll_le hD ht)⟩

/-- **No infinite sequence of legal payments.**  Under the same hypotheses no infinite chain of
states is linked by legal payments. -/
theorem no_infinite_chain [Fintype V] (hN : N.Drains) (f : ℕ → State V) :
    ¬ ∀ n, N.Step (f n) (f (n + 1)) := by
  intro hf
  obtain ⟨D, hD⟩ := N.exists_depth hN
  have reach : ∀ n, ReflTransGen N.Step (f 0) (f n) := by
    intro n
    induction n with
    | zero => exact ReflTransGen.refl
    | succ n ih => exact ih.tail (hf n)
  have cnt : ∀ n, (f n).paidAll = (f 0).paidAll + n := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih =>
      obtain ⟨p, -, hp⟩ := hf n
      rw [hp, paidAll_pay, ih]
      omega
  have h1 := N.paidAll_le hD (reach (Fintype.card V * payBound (f 0).total D + 1))
  rw [cnt] at h1
  omega

/-- **Every state settles.**  Under the same hypotheses every state has a complete sequence of
legal payments. -/
theorem exists_complete [Fintype V] (hN : N.Drains) (s : State V) : ∃ l, N.Complete s l := by
  refine (N.wellFounded_step hN).induction (C := fun s => ∃ l, N.Complete s l) s ?_
  intro s ih
  by_cases hs : s.Settled
  · exact ⟨[], trivial, hs⟩
  · have hex : ∃ h, 1 < s.stock h := by
      by_contra hcon
      refine hs (fun h => ?_)
      by_contra hh
      exact hcon ⟨h, by omega⟩
    obtain ⟨h, hh⟩ := hex
    obtain ⟨l, hl1, hl2⟩ := ih (N.pay s h) (show N.Step s (N.pay s h) from ⟨h, hh, rfl⟩)
    exact ⟨h :: l, ⟨hh, hl1⟩, hl2⟩

/-- **The end of the work.**  Under the same hypotheses every legal sequence extends to a complete
one.  At its end no register holds more than one unit, and every register that opened with at
least one unit holds exactly one. -/
theorem legal_extends [Fintype V] (hN : N.Drains) {s : State V} {l : List V}
    (hl : N.Legal s l) :
    ∃ l', N.Complete s (l ++ l') ∧ ∀ x, 1 ≤ s.stock x → (N.run s (l ++ l')).stock x = 1 := by
  obtain ⟨c, hc⟩ := N.exists_complete hN s
  obtain ⟨l', hl', -⟩ := N.legal_extends_to_complete hl hc
  exact ⟨l', hl', fun x hx => N.stock_eq_one_of_complete hl' hx⟩

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.total_run
#print axioms OPH.PayRule.Network.total_work
#print axioms OPH.PayRule.Network.legal_count_le_payBound
#print axioms OPH.PayRule.Network.legal_length_le_bound
#print axioms OPH.PayRule.Network.legalWork_payers_length_le
#print axioms OPH.PayRule.Network.wellFounded_step
#print axioms OPH.PayRule.Network.no_infinite_chain
#print axioms OPH.PayRule.Network.exists_complete
#print axioms OPH.PayRule.Network.legal_extends
#print axioms OPH.PayRule.payBound_closed
