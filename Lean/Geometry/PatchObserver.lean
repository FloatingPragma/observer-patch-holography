import Geometry.ObserverReceiptShells

set_option autoImplicit false

/-!
# A patch of observers is an observer

A patch is a set `S` of homes on any contact graph. Its pooled journal after `k` rounds
holds every entry that one of its members holds. The theorems show that this pool behaves
as one journal: it is the ball of radius `k` around the patch, it grows by one contact per
round, it agrees with the pool of every other patch, and the union of two patches has the
union of the two pools. Rounds count updates of a journal. They are no elapsed time.

`Holds` and the ball of a single home come from `Geometry.ObserverReceiptShells`. An entry
here also carries a reading, copied unchanged from journal to journal.
-/

namespace OPH.PatchObserver

open OPH.ObserverReceiptShells

variable {V L : Type*} (G : SimpleGraph V) (first : V → L)

/-- The entry `(origin, reading)` in the journal of one home. Round zero writes the home's own
first reading. Each later round keeps the journal and copies the entries of the neighbours. -/
def Entry : ℕ → V → V → L → Prop
  | 0, home, origin, reading => home = origin ∧ reading = first home
  | k + 1, home, origin, reading =>
    Entry k home origin reading ∨ ∃ peer, G.Adj home peer ∧ Entry k peer origin reading

/-- The pooled journal of the patch `S`. -/
def Pool (S : Set V) (k : ℕ) (origin : V) (reading : L) : Prop :=
  ∃ home ∈ S, Entry G first k home origin reading

variable {G first}

/-- Copies are faithful: a journal holds the origin's own first reading or nothing. -/
theorem entry_iff {k : ℕ} {home origin : V} {reading : L} :
    Entry G first k home origin reading ↔ Holds G k home origin ∧ reading = first origin := by
  induction k generalizing home with
  | zero =>
    constructor
    · rintro ⟨rfl, h⟩
      exact ⟨rfl, h⟩
    · rintro ⟨h, hr⟩
      obtain rfl : home = origin := h
      exact ⟨rfl, hr⟩
  | succ k ih =>
    simp only [Entry, Holds, ih]
    constructor
    · rintro (⟨h, hr⟩ | ⟨peer, ha, h, hr⟩)
      · exact ⟨.inl h, hr⟩
      · exact ⟨.inr ⟨peer, ha, h⟩, hr⟩
    · rintro ⟨h | ⟨peer, ha, h⟩, hr⟩
      · exact .inl ⟨h, hr⟩
      · exact .inr ⟨peer, ha, h, hr⟩

/-- The pooled journal after `k` rounds holds exactly the homes within `k` contacts of the
patch, each with its own first reading. -/
theorem pool_iff_ball {S : Set V} {k : ℕ} {origin : V} {reading : L} :
    Pool G first S k origin reading ↔
      (∃ home ∈ S, G.Reachable home origin ∧ G.dist home origin ≤ k) ∧
        reading = first origin := by
  simp only [Pool, entry_iff, holds_iff_graph_ball]
  constructor
  · rintro ⟨home, hS, h, hr⟩
    exact ⟨⟨home, hS, h⟩, hr⟩
  · rintro ⟨⟨home, hS, h⟩, hr⟩
    exact ⟨home, hS, h, hr⟩

/-- A patch of one home is that home. -/
theorem pool_singleton {home : V} {k : ℕ} {origin : V} {reading : L} :
    Pool G first {home} k origin reading ↔ Entry G first k home origin reading := by
  simp [Pool]

/-- The pool obeys the rule of a single journal: it keeps what it holds and copies what the
neighbours of the patch hold. -/
theorem pool_succ {S : Set V} {k : ℕ} {origin : V} {reading : L} :
    Pool G first S (k + 1) origin reading ↔
      Pool G first S k origin reading ∨
        Pool G first {peer | ∃ home ∈ S, G.Adj home peer} k origin reading := by
  simp only [Pool, Entry, Set.mem_setOf_eq]
  constructor
  · rintro ⟨home, hS, h | ⟨peer, ha, h⟩⟩
    · exact .inl ⟨home, hS, h⟩
    · exact .inr ⟨peer, ⟨home, hS, ha⟩, h⟩
  · rintro (⟨home, hS, h⟩ | ⟨peer, ⟨home, hS, ha⟩, h⟩)
    · exact ⟨home, hS, .inl h⟩
    · exact ⟨home, hS, .inr ⟨peer, ha, h⟩⟩

/-- Two patches give the same reading for every origin that both hold, at any two rounds. -/
theorem patches_agree {S T : Set V} {k l : ℕ} {origin : V} {a b : L}
    (ha : Pool G first S k origin a) (hb : Pool G first T l origin b) : a = b :=
  (pool_iff_ball.1 ha).2.trans (pool_iff_ball.1 hb).2.symm

/-- A common home gives two patches something to compare: both hold its whole journal. -/
theorem common_home {S T : Set V} {home : V} (hS : home ∈ S) (hT : home ∈ T) {k : ℕ}
    {origin : V} {reading : L} (h : Entry G first k home origin reading) :
    Pool G first S k origin reading ∧ Pool G first T k origin reading :=
  ⟨⟨home, hS, h⟩, ⟨home, hT, h⟩⟩

/-- The union of two patches is a patch, and its pool is the union of their pools. -/
theorem pool_union {S T : Set V} {k : ℕ} {origin : V} {reading : L} :
    Pool G first (S ∪ T) k origin reading ↔
      Pool G first S k origin reading ∨ Pool G first T k origin reading := by
  simp only [Pool, Set.mem_union, or_and_right, exists_or]

#print axioms pool_iff_ball
#print axioms pool_succ
#print axioms patches_agree
#print axioms common_home
#print axioms pool_union

end OPH.PatchObserver
