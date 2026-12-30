import LeastAction

namespace LateSource
open PairedReleases

variable {V : Type} [DecidableEq V] {homes : List V} {door : V → Nat → Option V}
  {total : V → Nat}

/-- Admitted initial stocks and grants are counted per home. A delayed admission
can change the funding at one home; its new total must lie within the common budget. -/
inductive Delayed (homes : List V) (door : V → Nat → Option V) (total : V → Nat) :
    (V → Nat) → (V → Nat) → Prop
  | start (funds) (le : ∀ u, funds u ≤ total u) :
      Delayed homes door total funds (fun _ => 0)
  | grant {funds counts} (prior : Delayed homes door total funds counts) (u)
      (within : ∀ x, bump funds u x ≤ total x) :
      Delayed homes door total (bump funds u) counts
  | pay {funds counts} (prior : Delayed homes door total funds counts) (u)
      (covered : counts u + 2 ≤ funds u + incoming door counts u homes) :
      Delayed homes door total funds (bump counts u)

/-- Moving all funding to the opening preserves legality of the observed
payment sequence, even when a delayed grant was silent. -/
theorem payWithBudget {funds counts : V → Nat} (s : Delayed homes door total funds counts) :
    (∀ u, funds u ≤ total u) ∧ Reachable homes door total counts := by
  induction s with
  | start _ le => exact ⟨le, .zero⟩
  | grant _ _ within ih => exact ⟨within, ih.2⟩
  | pay _ u covered ih =>
    exact ⟨ih.1, .pay ih.2 (Nat.le_trans covered (Nat.add_le_add_right (ih.1 u) _))⟩

/-- Every home made the same number of issues under the two placements of
funding once the whole common budget has arrived and both runs have settled. -/
theorem sameCounts {a b : V → Nat}
    (early : Delayed homes door total total a) (late : Delayed homes door total total b)
    (stableA : ∀ u, total u + incoming door a u homes ≤ a u + 1)
    (stableB : ∀ u, total u + incoming door b u homes ≤ b u + 1) (u : V) : a u = b u :=
  Nat.le_antisymm (leastAction stableB (payWithBudget early).2 u)
    (leastAction stableA (payWithBudget late).2 u)

def tally (hit : Nat → Bool) : Nat → Nat
  | 0 => 0
  | n+1 => tally hit n + if hit n then 1 else 0

/-- At each payer the first n issues followed by the next m have a port total
equal to the sum of the two measured subintervals. -/
theorem splitPort (hit : Nat → Bool) (n m : Nat) :
    tally hit (n+m) = tally hit n + tally (fun i => hit (n+i)) m := by
  induction m with
  | zero => simp [tally]
  | succ m ih =>
    change tally hit (n+m) + _ = tally hit n + (tally (fun i => hit (n+i)) m + _)
    rw [ih, Nat.add_assoc]
    rfl

theorem earlyPort {a b : V → Nat}
    (early : Delayed homes door total total a) (late : Delayed homes door total total b)
    (stableA : ∀ u, total u + incoming door a u homes ≤ a u + 1)
    (stableB : ∀ u, total u + incoming door b u homes ≤ b u + 1)
    (u : V) (hit : Nat → Bool) (blank extra : Nat) (cut : b u = blank + extra) :
    tally hit (a u) = tally hit blank + tally (fun i => hit (blank+i)) extra := by
  rw [sameCounts early late stableA stableB u, cut, splitPort]
end LateSource
