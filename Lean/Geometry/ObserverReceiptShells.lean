import Mathlib.Combinatorics.SimpleGraph.Metric

set_option autoImplicit false

/-!
# Observer-centred shells of first receipts

Each site initially records its own origin. At local version `k+1` it retains
its earlier origins and incorporates those in each mutually enrolled neighbour's
version-`k` snapshot. The proposition below concerns the origin set projected
from these records. Duplicate copies and the tie-breaking ingress leave that
set unchanged. Every graph may be used; no spatial placement is an input.
Versions and distances in these theorems count record comparisons and enrolled
hops. Identifying an angular bearing, physical radius or cosmological expansion
requires additional measurements.
-/

namespace OPH.ObserverReceiptShells

variable {V : Type*} (G : SimpleGraph V)

/-- Membership in the receiver's retained catalogue of origin-labelled facts. -/
def Holds : ℕ → V → V → Prop
  | 0, receiver, origin => receiver = origin
  | k + 1, receiver, origin =>
    Holds k receiver origin ∨ ∃ peer, G.Adj receiver peer ∧ Holds k peer origin

/-- One version incorporates the previous catalogue without removing an origin. -/
theorem retained {k : ℕ} {receiver origin : V} (h : Holds G k receiver origin) :
    Holds G (k + 1) receiver origin :=
  Or.inl h

/-- Reachability bound without a connectedness assumption. -/
theorem holds_iff_walk_le (k : ℕ) (receiver origin : V) :
    Holds G k receiver origin ↔ ∃ p : G.Walk receiver origin, p.length ≤ k := by
  induction k generalizing receiver with
  | zero =>
    constructor
    · intro h
      change receiver = origin at h
      subst receiver
      exact ⟨.nil, le_rfl⟩
    · rintro ⟨p, hp⟩
      exact SimpleGraph.Walk.eq_of_length_eq_zero (Nat.eq_zero_of_le_zero hp)
  | succ k ih =>
    constructor
    · rintro (h | ⟨peer, hedge, hpeer⟩)
      · obtain ⟨p, hp⟩ := (ih receiver).1 h
        exact ⟨p, Nat.le_succ_of_le hp⟩
      · obtain ⟨p, hp⟩ := (ih peer).1 hpeer
        exact ⟨.cons hedge p, Nat.succ_le_succ hp⟩
    · rintro ⟨p, hp⟩
      cases p with
      | nil => exact Or.inl ((ih _).2 ⟨.nil, Nat.zero_le k⟩)
      | cons hedge tail =>
        exact Or.inr ⟨_, hedge, (ih _).2 ⟨tail, Nat.le_of_succ_le_succ hp⟩⟩

/-- The catalogue is exactly the graph ball; unreachable origins are excluded explicitly. -/
theorem holds_iff_graph_ball (k : ℕ) (receiver origin : V) :
    Holds G k receiver origin ↔ G.Reachable receiver origin ∧ G.dist receiver origin ≤ k := by
  rw [holds_iff_walk_le]
  constructor
  · rintro ⟨p, hp⟩
    exact ⟨⟨p⟩, (G.dist_le p).trans hp⟩
  · rintro ⟨h, hd⟩
    obtain ⟨p, hp⟩ := h.exists_walk_length_eq_dist
    exact ⟨p, hp ▸ hd⟩

/-- A receiver first holds an origin at version k+1 exactly when their distance is k+1. -/
theorem new_receipt_iff_graph_shell (k : ℕ) (receiver origin : V) :
    (Holds G (k + 1) receiver origin ∧ ¬ Holds G k receiver origin) ↔
      G.Reachable receiver origin ∧ G.dist receiver origin = k + 1 := by
  rw [holds_iff_graph_ball, holds_iff_graph_ball]
  constructor
  · rintro ⟨⟨hr, hle⟩, hprev⟩
    have hlow : ¬ G.dist receiver origin ≤ k := fun hd => hprev ⟨hr, hd⟩
    exact ⟨hr, by omega⟩
  · rintro ⟨hr, hd⟩
    exact ⟨⟨hr, hd.le⟩, fun h => by omega⟩

#print axioms holds_iff_graph_ball
#print axioms new_receipt_iff_graph_shell

end OPH.ObserverReceiptShells
