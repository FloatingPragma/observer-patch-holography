import ObserverPatchHolography.PayRule.Stop

/-!
# The repair law: one extra unit

WHAT IS READ.  The network, the states and the legal payments of
`ObserverPatchHolography.PayRule.Settlement` on a finite set of registers, with the paths to a
collector of `ObserverPatchHolography.PayRule.Stop`.  Two openings have the same gateways, the
same hands, the same payment counts and the same units collected.  The fuller one holds one
further unit at the register `x₀` (`State.oneMore`).

WHAT IS ASSUMED.  Every register has a path of gateways to a collector (`Network.Drains`), and
every register of the smaller opening holds at least one unit.  A payment is one step, as in
`ObserverPatchHolography.PayRule.Settlement`: no unit is in flight.

WHAT IS PROVED.

* `Network.step_iff_of_oneSurplus`: when one register holds two units and every other register
  holds one (`OneSurplus`), the only legal payment is the payment of that register.
* `Network.Chain`: an unbranched chain of payments.  In each of its states exactly one register
  holds two units and pays through the gateway its hand shows.  A payment to a register continues
  the chain there, and a payment to a collector ends it.  `Network.exists_chain` and
  `Network.Chain.unique`: from every such state there is exactly one chain.
* `Network.extra_unit`: the payments of the fuller opening are the payments of the smaller one
  followed by one chain.  The chain starts at `x₀` in the final state of the smaller opening with
  the extra unit added, so the hands that steer it are the hands that the settlement of the
  smaller opening leaves.  Every complete sequence of the fuller opening pays every register as
  often as a complete sequence of the smaller opening plus the payments of that register in the
  chain.  At the end every register holds one unit, and the collectors hold one unit more.

A position in a sequence of payments is a work index.  It is no time of any observer.
-/

namespace OPH.PayRule

variable {V : Type*} [DecidableEq V]

/-- The state `s` with one further unit at register `x₀`. -/
def State.oneMore (s : State V) (x₀ : V) : State V :=
  s.addStock (fun y => if y = x₀ then 1 else 0)

/-- The stock of a register after one unit is added at `x₀`. -/
theorem State.oneMore_stock (s : State V) (x₀ y : V) :
    (s.oneMore x₀).stock y = s.stock y + if y = x₀ then 1 else 0 := rfl

/-- Adding one unit leaves the hands where they stand. -/
theorem State.oneMore_hand (s : State V) (x₀ : V) : (s.oneMore x₀).hand = s.hand := rfl

/-- Adding one unit leaves the units collected as they are. -/
theorem State.oneMore_collected (s : State V) (x₀ : V) :
    (s.oneMore x₀).collected = s.collected := rfl

/-- Register `x` holds two units and every other register holds one. -/
def OneSurplus (t : State V) (x : V) : Prop :=
  t.stock x = 2 ∧ ∀ y, y ≠ x → t.stock y = 1

namespace Network

/-- An unbranched chain of payments from the state `t`, starting at register `x`.  In each of its
states the paying register is the one register that holds two units, and it pays through the
gateway its hand shows.  A payment to a register continues the chain at that register, and a
payment to a collector ends it. -/
inductive Chain (N : Network V) : State V → V → List V → Prop
  /-- The register with two units pays into a collector, and the chain ends. -/
  | last {t : State V} {x : V} (hx : OneSurplus t x) (hk : N.near x (t.hand x) = none) :
      Chain N t x [x]
  /-- The register with two units pays into the register `y`, which continues the chain. -/
  | next {t : State V} {x y : V} {l : List V} (hx : OneSurplus t x)
      (hk : N.near x (t.hand x) = some y) (hl : Chain N (N.pay t x) y l) :
      Chain N t x (x :: l)

section Payment

variable (N : Network V)

/-- When `x` holds two units and every other register one, the only legal payment is the
payment of `x`. -/
theorem step_iff_of_oneSurplus {t t' : State V} {x : V} (hx : OneSurplus t x) :
    N.Step t t' ↔ t' = N.pay t x := by
  constructor
  · rintro ⟨h, hh, rfl⟩
    by_cases e : h = x
    · rw [e]
    · have h1 := hx.2 h e
      exact absurd hh (by omega)
  · rintro rfl
    have h2 := hx.1
    exact ⟨x, by omega, rfl⟩

/-- When the register with two units pays into a collector, every register holds one unit. -/
theorem stock_pay_of_none {t : State V} {x : V} (hx : OneSurplus t x)
    (hk : N.near x (t.hand x) = none) (z : V) : (N.pay t x).stock z = 1 := by
  have hn : (none : Option V) ≠ some z := nofun
  rw [pay_stock, hk, if_neg hn]
  by_cases e : z = x
  · rw [if_pos e]
    have h2 : t.stock z = 2 := by rw [e]; exact hx.1
    omega
  · rw [if_neg e]
    have h1 := hx.2 z e
    omega

/-- When the register with two units pays into the register `y`, then `y` is the one register
with two units. -/
theorem oneSurplus_pay_of_some {t : State V} {x y : V} (hx : OneSurplus t x)
    (hk : N.near x (t.hand x) = some y) : OneSurplus (N.pay t x) y := by
  refine ⟨?_, fun z hz => ?_⟩
  · rw [pay_stock, hk, if_pos (rfl : (some y : Option V) = some y)]
    by_cases e : y = x
    · rw [if_pos e]
      have h2 : t.stock y = 2 := by rw [e]; exact hx.1
      omega
    · rw [if_neg e]
      have h1 := hx.2 y e
      omega
  · have hn : ¬ ((some y : Option V) = some z) := fun h => hz (Option.some.inj h).symm
    rw [pay_stock, hk, if_neg hn]
    by_cases e : z = x
    · rw [if_pos e]
      have h2 : t.stock z = 2 := by rw [e]; exact hx.1
      omega
    · rw [if_neg e]
      have h1 := hx.2 z e
      omega

end Payment

/-- A chain starts at its register. -/
theorem Chain.head_eq {N : Network V} {t : State V} {x : V} {l : List V}
    (h : N.Chain t x l) : l.head? = some x := by
  cases h <;> rfl

/-- The payments of a chain are legal. -/
theorem Chain.legal {N : Network V} {t : State V} {x : V} {l : List V}
    (h : N.Chain t x l) : N.Legal t l := by
  induction h with
  | last hx _ =>
    have h2 := hx.1
    exact ⟨by omega, trivial⟩
  | next hx _ _ ih =>
    have h2 := hx.1
    exact ⟨by omega, ih⟩

/-- At the end of a chain every register holds one unit. -/
theorem Chain.stock_end {N : Network V} {t : State V} {x : V} {l : List V}
    (h : N.Chain t x l) (z : V) : (N.run t l).stock z = 1 := by
  induction h with
  | last hx hk => exact stock_pay_of_none N hx hk z
  | next _ _ _ ih => exact ih

/-- A chain hands exactly one unit to a collector. -/
theorem Chain.collected_end {N : Network V} {t : State V} {x : V} {l : List V}
    (h : N.Chain t x l) : (N.run t l).collected = t.collected + 1 := by
  induction h with
  | last _ hk => simp [run_cons, pay_collected, hk]
  | next _ hk _ ih => simp [run_cons, ih, pay_collected, hk]

/-- **One chain.**  From a state with one register at two units there is at most one chain. -/
theorem Chain.unique {N : Network V} {t : State V} {x : V} {l l' : List V}
    (h : N.Chain t x l) (h' : N.Chain t x l') : l = l' := by
  induction h generalizing l' with
  | last _ hk =>
    cases h' with
    | last _ _ => rfl
    | next _ hk' _ =>
      rw [hk] at hk'
      cases hk'
  | next _ hk _ ih =>
    cases h' with
    | last _ hk' =>
      rw [hk] at hk'
      cases hk'
    | next _ hk' hl' =>
      rw [hk] at hk'
      cases hk'
      rw [ih hl']

section Settle

variable (N : Network V)

/-- **A chain exists.**  If every register of a finite network has a path of gateways to a
collector, every state with one register at two units and every other register at one has a
chain from that register. -/
theorem exists_chain [Fintype V] (hN : N.Drains) (t : State V) :
    ∀ x, OneSurplus t x → ∃ l, N.Chain t x l := by
  refine (N.wellFounded_step hN).induction
    (C := fun t => ∀ x, OneSurplus t x → ∃ l, N.Chain t x l) t ?_
  intro t ih x hx
  cases hk : N.near x (t.hand x) with
  | none => exact ⟨[x], Chain.last hx hk⟩
  | some y =>
    have h2 := hx.1
    have hs : N.Step t (N.pay t x) := ⟨x, by omega, rfl⟩
    obtain ⟨l, hl⟩ := ih (N.pay t x) hs y (N.oneSurplus_pay_of_some hx hk)
    exact ⟨x :: l, Chain.next hx hk hl⟩

/-- **One extra unit.**  Let every register of the finite network have a path of gateways to a
collector, let every register of the opening `o` hold at least one unit, and let `c` be a complete
sequence of `o`.  Then the opening with one further unit at `x₀` is settled by `c` followed by one
chain that starts at `x₀` in the final state of `c` with the extra unit, so the hands that steer
the chain are those that `c` leaves.  Every complete sequence of the fuller opening pays each
register as often as `c` and the chain together.  At its end every register holds one unit, and
the collectors hold one unit more than at the end of `c`. -/
theorem extra_unit [Fintype V] (hN : N.Drains) {o : State V} (h1 : ∀ y, 1 ≤ o.stock y)
    {c : List V} (hc : N.Complete o c) (x₀ : V) :
    ∃ chain : List V,
      N.Chain ((N.run o c).oneMore x₀) x₀ chain
      ∧ N.Complete (o.oneMore x₀) (c ++ chain)
      ∧ (∀ c' : List V, N.Complete (o.oneMore x₀) c' →
          ∀ y, c'.count y = c.count y + chain.count y)
      ∧ (∀ y, (N.run (o.oneMore x₀) (c ++ chain)).stock y = 1)
      ∧ (N.run (o.oneMore x₀) (c ++ chain)).collected = (N.run o c).collected + 1 := by
  obtain ⟨hl, hrun⟩ := N.legal_addStock hc.1 (fun y => if y = x₀ then 1 else 0)
  have hrun' : N.run (o.oneMore x₀) c = (N.run o c).oneMore x₀ := hrun
  have hone : OneSurplus ((N.run o c).oneMore x₀) x₀ := by
    refine ⟨?_, fun y hy => ?_⟩
    · rw [State.oneMore_stock, if_pos (rfl : x₀ = x₀)]
      have h3 := N.stock_eq_one_of_complete hc (h1 x₀)
      omega
    · rw [State.oneMore_stock, if_neg hy]
      have h3 := N.stock_eq_one_of_complete hc (h1 y)
      omega
  obtain ⟨chain, hch⟩ := N.exists_chain hN _ x₀ hone
  have hcomp : N.Complete (o.oneMore x₀) (c ++ chain) := by
    refine ⟨N.legal_append.mpr ⟨hl, ?_⟩, fun y => ?_⟩
    · rw [hrun']
      exact hch.legal
    · have h3 := hch.stock_end y
      rw [run_append, hrun']
      omega
  refine ⟨chain, hch, hcomp, fun c' hc' y => ?_, fun y => ?_, ?_⟩
  · rw [N.complete_count_eq hc' hcomp y, List.count_append]
  · rw [run_append, hrun', hch.stock_end y]
  · rw [run_append, hrun', hch.collected_end, State.oneMore_collected]

end Settle

end Network

end OPH.PayRule

#print axioms OPH.PayRule.Network.step_iff_of_oneSurplus
#print axioms OPH.PayRule.Network.Chain.unique
#print axioms OPH.PayRule.Network.exists_chain
#print axioms OPH.PayRule.Network.extra_unit
