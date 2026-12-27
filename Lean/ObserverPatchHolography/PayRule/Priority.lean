import ObserverPatchHolography.PayRule.Service
import ObserverPatchHolography.PayRule.Labels
import Mathlib.Util.AssertNoSorry

/-!
# The repair law: another priority changes no count where the grants agree

WHAT IS READ.  The service of `ObserverPatchHolography.PayRule.Service` on a finite network: the
bank after every half-service, its ledger (the stocks with every pending unit counted at the register
it waits for, the hands, the payment counts through every side and the units collected) and the
counts of a bank (`Bank.counts`, from `ObserverPatchHolography.PayRule.Labels`).

WHAT IS ASSUMED.  A preparation that only grants (`grantPrep`): before half-service `n` it adds
`g n b x` units to the stock of every register `x` of the bank `b`, and changes nothing else.  The
grants may depend on the half-service and on the bank, so a program whose decisions change the grants
is admitted.  Each of the two compared services has its own priority lists, its own lanes, its own
first lane and its own schedule, with the lane rule (`Network.LaneRule`) and a schedule of the lane
rule (`LaneSchedule`).  Both start from one bank with no unit in flight.  The rule of records is the
same in both; no statement reads it.

WHAT IS PROVED.
* `Network.ledger_grant`: a grant adds its units to the ledger.
* `Network.serviceWork_spec`: the first `T` half-services of such a service are one legal work of
  grants and atomic payments on the ledger (`ObserverPatchHolography.PayRule.Settlement`): in each
  half-service the grants of the preparation, then the payments of the issue.  The work ends in the
  ledger after `T` half-services, and it grants every register the units that the preparations
  granted it.
* `Network.priority_keeps_counts` (what the proofs leave, part (b)): if after `T₁` half-services of
  the first service and `T₂` of the second no register holds more than one unit, and every register
  has received the same total of grants in both, the two banks have the same stocks, hands, payment
  counts through every side and units collected.

The proof joins `Network.ledger_serve` (built on `Network.half_ledger`) with `Network.work_final_eq`.
A half-service is a work index.  It is no time of any observer.
-/

namespace OPH.PayRule

variable {V B P : Type*} [DecidableEq V]

/-- The bank with `g x` further units at every register `x`, and nothing else changed. -/
def Bank.grant (b : Bank V B P) (g : V → ℕ) : Bank V B P where
  regs x := { b.regs x with stock := (b.regs x).stock + g x }
  mail := b.mail
  collected := b.collected

/-- The preparation that only grants: before half-service `n` it grants `g n b x` units to every
register `x` of the bank `b`. -/
def grantPrep (g : ℕ → Bank V B P → V → ℕ) (n : ℕ) (b : Bank V B P) : Bank V B P :=
  b.grant (g n b)

namespace Network

variable (N : Network V)

/-! ## Works of grants and payments -/

/-- The payments of the list `l` as a work. -/
def payActs (l : List V) : List (Action V) := l.map Action.pay

/-- The grants of `g x` units to the registers `x` of the list `l`, one register after another. -/
def grantActs (l : List V) (g : V → ℕ) : List (Action V) := l.map (fun x => Action.grant x (g x))

/-- Two works one after the other end where the second ends from the end of the first. -/
theorem work_append (s : State V) (w₁ w₂ : List (Action V)) :
    N.work s (w₁ ++ w₂) = N.work (N.work s w₁) w₂ := List.foldl_append

/-- Two works one after the other are legal exactly when the first is legal and the second is legal
from the end of the first. -/
theorem legalWork_append : ∀ {s : State V} {w₁ w₂ : List (Action V)},
    N.LegalWork s (w₁ ++ w₂) ↔ N.LegalWork s w₁ ∧ N.LegalWork (N.work s w₁) w₂
  | _, [], _ => ⟨fun h => ⟨trivial, h⟩, fun h => h.2⟩
  | s, .pay h :: w, w₂ => by
    show (1 < s.stock h ∧ N.LegalWork (N.pay s h) (w ++ w₂))
      ↔ (1 < s.stock h ∧ N.LegalWork (N.pay s h) w) ∧ N.LegalWork (N.work (N.pay s h) w) w₂
    rw [legalWork_append, and_assoc]
  | s, .grant x n :: w, w₂ => by
    show N.LegalWork (s.addStock (fun y => if y = x then n else 0)) (w ++ w₂)
      ↔ N.LegalWork (s.addStock (fun y => if y = x then n else 0)) w
        ∧ N.LegalWork (N.work (s.addStock (fun y => if y = x then n else 0)) w) w₂
    exact legalWork_append

/-- The grants of two works one after the other add up. -/
theorem granted_append : ∀ (w₁ w₂ : List (Action V)) (x : V),
    granted (w₁ ++ w₂) x = granted w₁ x + granted w₂ x
  | [], w₂, x => by
    show granted w₂ x = 0 + granted w₂ x
    rw [Nat.zero_add]
  | .pay _ :: w, w₂, x => granted_append w w₂ x
  | .grant y n :: w, w₂, x => by
    show (if x = y then n else 0) + granted (w ++ w₂) x
      = ((if x = y then n else 0) + granted w x) + granted w₂ x
    rw [granted_append w w₂ x, Nat.add_assoc]

/-- A work of payments is legal exactly when the payments are a legal sequence, it ends where the
sequence ends, and it grants nothing. -/
theorem payActs_spec : ∀ (s : State V) (l : List V),
    (N.LegalWork s (payActs l) ↔ N.Legal s l) ∧ N.work s (payActs l) = N.run s l
      ∧ ∀ x, granted (payActs l) x = 0
  | s, [] => ⟨Iff.rfl, rfl, fun _ => rfl⟩
  | s, h :: l => by
    obtain ⟨h1, h2, h3⟩ := payActs_spec (N.pay s h) l
    exact ⟨and_congr_right (fun _ => h1), h2, h3⟩

/-- Grants to registers named once each are legal, add their units to the stocks and grant each
named register its units. -/
theorem grantActs_spec (g : V → ℕ) : ∀ (s : State V) (l : List V), l.Nodup →
    N.LegalWork s (grantActs l g)
      ∧ N.work s (grantActs l g) = s.addStock (fun y => if y ∈ l then g y else 0)
      ∧ ∀ y, granted (grantActs l g) y = if y ∈ l then g y else 0
  | s, [], _ => by
    refine ⟨trivial, ?_, fun y => ?_⟩
    · refine State.ext ?_ rfl rfl rfl
      funext y
      show s.stock y = s.stock y + if y ∈ ([] : List V) then g y else 0
      simp
    · show 0 = if y ∈ ([] : List V) then g y else 0
      simp
  | s, x :: l, hl => by
    obtain ⟨hx, hl'⟩ := List.nodup_cons.mp hl
    obtain ⟨h1, h2, h3⟩ := grantActs_spec g (s.addStock (fun y => if y = x then g x else 0)) l hl'
    have key : ∀ y, (if y = x then g x else 0) + (if y ∈ l then g y else 0)
        = if y ∈ x :: l then g y else 0 := by
      intro y
      by_cases e : y = x
      · subst e
        simp [hx]
      · simp [e]
    refine ⟨h1, ?_, fun y => ?_⟩
    · show N.work (s.addStock (fun y => if y = x then g x else 0)) (grantActs l g) = _
      rw [h2]
      refine State.ext ?_ rfl rfl rfl
      funext y
      show s.stock y + (if y = x then g x else 0) + (if y ∈ l then g y else 0)
        = s.stock y + if y ∈ x :: l then g y else 0
      rw [Nat.add_assoc, key]
    · show (if y = x then g x else 0) + granted (grantActs l g) y = _
      rw [h3, key]

variable [Fintype V]

/-- The grants of `g x` units to every register `x`, one register after another. -/
noncomputable def grantAll (g : V → ℕ) : List (Action V) := grantActs Finset.univ.toList g

/-- The grants to every register are legal, add their units to the stocks and grant every register
its units. -/
theorem grantAll_spec (g : V → ℕ) (s : State V) :
    N.LegalWork s (grantAll g) ∧ N.work s (grantAll g) = s.addStock g
      ∧ ∀ x, granted (grantAll g) x = g x := by
  obtain ⟨h1, h2, h3⟩ := N.grantActs_spec g s Finset.univ.toList (Finset.nodup_toList _)
  have e : (fun y => if y ∈ (Finset.univ : Finset V).toList then g y else 0) = g := by
    funext y
    simp
  refine ⟨h1, ?_, fun x => ?_⟩
  · show N.work s (grantActs Finset.univ.toList g) = s.addStock g
    rw [h2, e]
  · show granted (grantActs Finset.univ.toList g) x = g x
    rw [h3 x]
    simp

/-! ## The ledger under a preparation that grants -/

/-- A grant changes no slot and no unit pending. -/
theorem pend_grant (b : Bank V B P) (g : V → ℕ) (x : V) : N.pend (b.grant g) x = N.pend b x := rfl

/-- **A grant adds its units to the ledger.** -/
theorem ledger_grant (b : Bank V B P) (g : V → ℕ) :
    N.ledger (b.grant g) = (N.ledger b).addStock g := by
  refine State.ext ?_ rfl rfl rfl
  funext x
  show (b.regs x).stock + g x + N.pend (b.grant g) x = (b.regs x).stock + N.pend b x + g x
  rw [pend_grant, Nat.add_right_comm]

/-- With no unit in flight the ledger is the counts of the bank. -/
theorem ledger_eq_counts {b : Bank V B P} (hb : ∀ u k, b.mail u k = none) :
    N.ledger b = b.counts := by
  refine State.ext ?_ rfl rfl rfl
  funext x
  exact N.ledger_stock_eq hb x

variable (Q : Records V B P)

/-- The work of the first `T` half-services of a service whose preparation only grants: in each
half-service the grants of the preparation, then the payments of the issue. -/
noncomputable def serviceWork (prio : V → List (V × Fin 3)) (g : ℕ → Bank V B P → V → ℕ)
    (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P) : ℕ → List (Action V)
  | 0 => []
  | T + 1 => serviceWork prio g sched b₀ T
      ++ (grantAll (g T (N.history Q prio (grantPrep g) sched b₀ T))
        ++ payActs (N.paysAt Q prio (grantPrep g) sched b₀ T))

/-- **The service is one legal work of grants and atomic payments.**  Under the lane rule, with no
unit in flight at the start and a preparation that only grants, the first `T` half-services are a
legal work on the ledger at the start.  It ends in the ledger after `T` half-services and grants every
register the units that the preparations of these half-services granted it. -/
theorem serviceWork_spec (prio : V → List (V × Fin 3)) (lane : V → Bool) (first : Bool)
    (g : ℕ → Bank V B P → V → ℕ) (sched : ℕ → Bank V B P → List V × List V) (b₀ : Bank V B P)
    (hR : N.LaneRule prio lane) (hsched : LaneSchedule lane first sched)
    (hb₀ : ∀ u k, b₀.mail u k = none) : ∀ T,
    N.LegalWork (N.ledger b₀) (N.serviceWork Q prio g sched b₀ T)
      ∧ N.work (N.ledger b₀) (N.serviceWork Q prio g sched b₀ T)
        = N.ledger (N.history Q prio (grantPrep g) sched b₀ T)
      ∧ ∀ x, granted (N.serviceWork Q prio g sched b₀ T) x
        = ∑ n ∈ Finset.range T, g n (N.history Q prio (grantPrep g) sched b₀ n) x
  | 0 => ⟨trivial, rfl, fun _ => (Finset.sum_range_zero _).symm⟩
  | T + 1 => by
    obtain ⟨h1, h2, h3⟩ := serviceWork_spec prio lane first g sched b₀ hR hsched hb₀ T
    obtain ⟨l1, l2⟩ := N.ledger_serve Q prio (grantPrep g) lane first sched b₀ hR hsched hb₀
      (fun _ _ _ _ h => h) T
    obtain ⟨a1, a2, a3⟩ := N.grantAll_spec (g T (N.history Q prio (grantPrep g) sched b₀ T))
      (N.ledger (N.history Q prio (grantPrep g) sched b₀ T))
    obtain ⟨p1, p2, p3⟩ := N.payActs_spec
      (N.ledger (grantPrep g T (N.history Q prio (grantPrep g) sched b₀ T)))
      (N.paysAt Q prio (grantPrep g) sched b₀ T)
    have eg : N.work (N.ledger (N.history Q prio (grantPrep g) sched b₀ T))
        (grantAll (g T (N.history Q prio (grantPrep g) sched b₀ T)))
        = N.ledger (grantPrep g T (N.history Q prio (grantPrep g) sched b₀ T)) := by
      rw [a2]
      exact (N.ledger_grant _ _).symm
    refine ⟨?_, ?_, fun x => ?_⟩
    · show N.LegalWork (N.ledger b₀) (N.serviceWork Q prio g sched b₀ T
        ++ (grantAll (g T (N.history Q prio (grantPrep g) sched b₀ T))
          ++ payActs (N.paysAt Q prio (grantPrep g) sched b₀ T)))
      rw [N.legalWork_append, h2, N.legalWork_append, eg]
      exact ⟨h1, a1, p1.mpr l1⟩
    · show N.work (N.ledger b₀) (N.serviceWork Q prio g sched b₀ T
        ++ (grantAll (g T (N.history Q prio (grantPrep g) sched b₀ T))
          ++ payActs (N.paysAt Q prio (grantPrep g) sched b₀ T))) = _
      rw [N.work_append, h2, N.work_append, eg, p2, l2]
    · show granted (N.serviceWork Q prio g sched b₀ T
        ++ (grantAll (g T (N.history Q prio (grantPrep g) sched b₀ T))
          ++ payActs (N.paysAt Q prio (grantPrep g) sched b₀ T))) x = _
      rw [granted_append, granted_append, h3, a3, p3, Finset.sum_range_succ, Nat.add_zero]

/-- **Another priority changes no count where the grants agree.**  Take two services on one finite
network from one bank with no unit in flight, each under the lane rule with its own priority lists,
lanes, first lane and schedule, and each with a preparation that only grants.  If after `T₁`
half-services of the first and `T₂` of the second no register holds more than one unit, and every
register has received the same total of grants in both, then the two banks have the same stocks,
hands, payment counts through every side and units collected. -/
theorem priority_keeps_counts {prio₁ prio₂ : V → List (V × Fin 3)} {lane₁ lane₂ : V → Bool}
    {first₁ first₂ : Bool} {sched₁ sched₂ : ℕ → Bank V B P → List V × List V}
    (g₁ g₂ : ℕ → Bank V B P → V → ℕ) (b₀ : Bank V B P)
    (hR₁ : N.LaneRule prio₁ lane₁) (hR₂ : N.LaneRule prio₂ lane₂)
    (hs₁ : LaneSchedule lane₁ first₁ sched₁) (hs₂ : LaneSchedule lane₂ first₂ sched₂)
    (hb₀ : ∀ u k, b₀.mail u k = none) {T₁ T₂ : ℕ}
    (e₁ : ∀ x, ((N.history Q prio₁ (grantPrep g₁) sched₁ b₀ T₁).regs x).stock ≤ 1)
    (e₂ : ∀ x, ((N.history Q prio₂ (grantPrep g₂) sched₂ b₀ T₂).regs x).stock ≤ 1)
    (hg : ∀ x, ∑ n ∈ Finset.range T₁, g₁ n (N.history Q prio₁ (grantPrep g₁) sched₁ b₀ n) x
      = ∑ n ∈ Finset.range T₂, g₂ n (N.history Q prio₂ (grantPrep g₂) sched₂ b₀ n) x) :
    (N.history Q prio₁ (grantPrep g₁) sched₁ b₀ T₁).counts
      = (N.history Q prio₂ (grantPrep g₂) sched₂ b₀ T₂).counts := by
  obtain ⟨w1, k1, r1⟩ := N.serviceWork_spec Q prio₁ lane₁ first₁ g₁ sched₁ b₀ hR₁ hs₁ hb₀ T₁
  obtain ⟨w2, k2, r2⟩ := N.serviceWork_spec Q prio₂ lane₂ first₂ g₂ sched₂ b₀ hR₂ hs₂ hb₀ T₂
  have m1 := N.mail_history Q prio₁ (grantPrep g₁) lane₁ first₁ sched₁ b₀ hR₁ hs₁ hb₀
    (fun _ _ _ _ h => h) T₁
  have m2 := N.mail_history Q prio₂ (grantPrep g₂) lane₂ first₂ sched₂ b₀ hR₂ hs₂ hb₀
    (fun _ _ _ _ h => h) T₂
  rw [N.ledger_eq_counts m1] at k1
  rw [N.ledger_eq_counts m2] at k2
  have s1 : (N.work (N.ledger b₀) (N.serviceWork Q prio₁ g₁ sched₁ b₀ T₁)).Settled := by
    rw [k1]
    exact e₁
  have s2 : (N.work (N.ledger b₀) (N.serviceWork Q prio₂ g₂ sched₂ b₀ T₂)).Settled := by
    rw [k2]
    exact e₂
  have hgr : granted (N.serviceWork Q prio₁ g₁ sched₁ b₀ T₁)
      = granted (N.serviceWork Q prio₂ g₂ sched₂ b₀ T₂) := by
    funext x
    rw [r1, r2]
    exact hg x
  rw [← k1, ← k2]
  exact N.work_final_eq w1 w2 hgr s1 s2

end Network

end OPH.PayRule

assert_no_sorry OPH.PayRule.Network.ledger_grant
assert_no_sorry OPH.PayRule.Network.serviceWork_spec
assert_no_sorry OPH.PayRule.Network.priority_keeps_counts

#print axioms OPH.PayRule.Network.ledger_grant
#print axioms OPH.PayRule.Network.serviceWork_spec
#print axioms OPH.PayRule.Network.priority_keeps_counts
