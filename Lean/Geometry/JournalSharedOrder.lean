import Geometry.ObserverReceiptShells
import Geometry.SourceNetLayeredOrder
import ObserverPatchHolography.PayRule.SharedOrder
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# One causal order for all observers

WHAT IS READ.  A contact graph `G` on the cells `V`: any simple graph, with no placement and no
assumption of connectedness.  The journals of `Geometry/ObserverReceiptShells.lean`: version `0` of
the journal of `j` holds `j`, and version `k + 1` keeps version `k` and adds every cell that version
`k` of a neighbour holds.  `Holds G k j i` says that version `k` of the journal of `j` has an entry
for cell `i`.  Only which cells a version holds enters here; the first readings and the suppliers
of the entries do not.  A record is a version of a journal, written `(m, i)` for version `m` of the
journal of `i` (the paper writes `(i, m)`); versions run through all whole numbers.  Record
`(m + 1, j)` reads `(m, j)` and `(m, k)` for every neighbour `k` of `j`: this is the one-layer read
`Read (contact G)` of `Geometry/SourceNetLayeredOrder.lean`.  `Precedes G e f` holds when `e` and
`f` are equal or a chain of reads leads from `e` to `f`.  `EntersAt G j i t` says that cell `i`
entered the journal of `j` at version `t`: version `t` holds it and no earlier version does.

WHAT IS ASSUMED.  Nothing beyond the graph.  A version is a work index of the journals.  It is no
time of any observer, and no statement uses a duration, a length or a chart.

WHAT IS PROVED.
* `walk_iff_holds`: a chain of `k` reads from cell `x` to cell `y`, each staying or crossing one
  contact, exists exactly when version `k` of the journal of `x` holds `y`.
* `precedes_iff_journal`: `(m, i)` precedes `(n, j)` exactly when `m ≤ n` and version `n - m` of
  the journal of `j` holds `i`.  Observer `j` reads it from its own journal.
* `entersAt_iff` (with `holds_iff_graph_ball`, the journal is a ball): `i` enters the journal of `j`
  at version `t` exactly when the two cells are joined and their distance is `t`.
  `entersAt_comm`: `t_j(i) = t_i(j)`.
* `shared_order` (the corollary "one causal order for all observers"): if `i` entered the journal of
  `j` at version `t`, then `j` entered the journal of `i` at version `t`, and for all versions
  `(m, i)` precedes `(n, j)` exactly when `m + t ≤ n`, and `(n, j)` precedes `(m, i)` exactly when
  `n + t ≤ m`.  So the statement that `j` reads from its journal and the one that `i` reads from
  its journal are parts of one relation.  `not_precedes_of_absent`: if `i` never enters the journal
  of `j`, no record of either precedes a record of the other.
* `precedes_iff_dist`: the formula `m + d(i, j) ≤ n` of the receipt order, with no precedence
  between cells that no walk joins.
* `precedes_least`: precedence is a partial order, no chain of reads returns to its start, the
  version rises along every chain, and every reflexive transitive relation that contains every
  read contains precedence.

The proofs compose `ObserverReceiptShells.holds_iff_walk_le`, `holds_iff_graph_ball` and
`retained` with `SourceNetLayeredOrder.layerPrec_iff_reflTransGen`, `layerPrec_antisymm` and
`Walk.succ_iff`, and with `PayRule.SharedOrder.causal_order` for the least order.
-/

namespace OPH.JournalSharedOrder

open Relation OPH.ObserverReceiptShells OPH.SourceNetLayeredOrder

variable {V : Type*} (G : SimpleGraph V)

/-- A record at cell `y` reads a record at cell `x` one version earlier when `x` is `y` itself or a
neighbour of `y`. -/
def contact (x y : V) : Prop := x = y ∨ G.Adj x y

/-- Record `e` precedes record `f`: they are equal, or a chain of reads leads from `e` to `f`.
A record `(m, i)` is version `m` of the journal of cell `i`. -/
def Precedes (e f : ℕ × V) : Prop := ReflTransGen (Read (contact G)) e f

/-- Cell `i` entered the journal of `j` at version `t`: version `t` holds it and no earlier version
does. -/
def EntersAt (j i : V) (t : ℕ) : Prop := Holds G t j i ∧ ∀ k, Holds G k j i → t ≤ k

/-- **Reads and journals.**  A chain of `k` reads from cell `x` to cell `y`, each staying or crossing
one contact, exists exactly when version `k` of the journal of `x` holds `y`. -/
theorem walk_iff_holds : ∀ (k : ℕ) (x y : V), Walk (contact G) k x y ↔ Holds G k x y
  | 0, x, y => by
    show Walk (contact G) 0 x y ↔ x = y
    constructor
    · exact fun h => h.zero_eq
    · rintro rfl
      exact Walk.nil x
  | k + 1, x, y => by
    show Walk (contact G) (k + 1) x y ↔ Holds G k x y ∨ ∃ peer, G.Adj x peer ∧ Holds G k peer y
    rw [Walk.succ_iff]
    constructor
    · rintro ⟨z, hxz | hxz, hw⟩
      · subst hxz
        exact Or.inl ((walk_iff_holds k x y).mp hw)
      · exact Or.inr ⟨z, hxz, (walk_iff_holds k z y).mp hw⟩
    · rintro (h | ⟨z, hxz, h⟩)
      · exact ⟨x, Or.inl rfl, (walk_iff_holds k x y).mpr h⟩
      · exact ⟨z, Or.inr hxz, (walk_iff_holds k z y).mpr h⟩

/-- Version `k` of the journal of `x` holds `y` exactly when version `k` of the journal of `y`
holds `x`. -/
theorem holds_comm (k : ℕ) (x y : V) : Holds G k x y ↔ Holds G k y x := by
  rw [holds_iff_walk_le, holds_iff_walk_le]
  constructor
  · rintro ⟨p, hp⟩
    exact ⟨p.reverse, by rw [SimpleGraph.Walk.length_reverse]; exact hp⟩
  · rintro ⟨p, hp⟩
    exact ⟨p.reverse, by rw [SimpleGraph.Walk.length_reverse]; exact hp⟩

/-- A journal keeps what an earlier version holds. -/
theorem holds_mono {k l : ℕ} (hkl : k ≤ l) {x y : V} (h : Holds G k x y) : Holds G l x y := by
  induction hkl with
  | refl => exact h
  | step _ ih => exact retained G ih

/-- **Observer `j` reads the order from its own journal.**  Record `(m, i)` precedes record `(n, j)`
exactly when `m ≤ n` and version `n - m` of the journal of `j` holds `i`. -/
theorem precedes_iff_journal (m n : ℕ) (i j : V) :
    Precedes G (m, i) (n, j) ↔ m ≤ n ∧ Holds G (n - m) j i := by
  unfold Precedes
  rw [← layerPrec_iff_reflTransGen]
  show m ≤ n ∧ Walk (contact G) (n - m) i j ↔ _
  rw [walk_iff_holds, holds_comm]

/-- **The version of entry is the distance.**  Cell `i` enters the journal of `j` at version `t`
exactly when a walk joins the two cells and their distance is `t`. -/
theorem entersAt_iff (j i : V) (t : ℕ) :
    EntersAt G j i t ↔ G.Reachable j i ∧ G.dist j i = t := by
  constructor
  · rintro ⟨h, hmin⟩
    obtain ⟨hr, hle⟩ := (holds_iff_graph_ball G t j i).mp h
    have h' : Holds G (G.dist j i) j i := (holds_iff_graph_ball G _ j i).mpr ⟨hr, le_rfl⟩
    exact ⟨hr, le_antisymm hle (hmin _ h')⟩
  · rintro ⟨hr, rfl⟩
    refine ⟨(holds_iff_graph_ball G _ j i).mpr ⟨hr, le_rfl⟩, fun k hk => ?_⟩
    exact ((holds_iff_graph_ball G k j i).mp hk).2

/-- **`t_j(i) = t_i(j)`.**  Cell `i` enters the journal of `j` at the version at which `j` enters
the journal of `i`. -/
theorem entersAt_comm (j i : V) (t : ℕ) : EntersAt G j i t ↔ EntersAt G i j t := by
  rw [entersAt_iff, entersAt_iff, SimpleGraph.dist_comm]
  constructor
  · rintro ⟨hr, hd⟩
    exact ⟨hr.symm, hd⟩
  · rintro ⟨hr, hd⟩
    exact ⟨hr.symm, hd⟩

/-- If cell `i` entered the journal of `j` at version `t`, record `(m, i)` precedes record `(n, j)`
exactly when `m + t ≤ n`. -/
theorem precedes_iff_entersAt {j i : V} {t : ℕ} (ht : EntersAt G j i t) (m n : ℕ) :
    Precedes G (m, i) (n, j) ↔ m + t ≤ n := by
  rw [precedes_iff_journal]
  constructor
  · rintro ⟨hmn, h⟩
    have := ht.2 _ h
    omega
  · intro h
    exact ⟨by omega, holds_mono G (by omega) ht.1⟩

/-- **One causal order for all observers.**  If cell `i` entered the journal of `j` at version `t`,
then `j` entered the journal of `i` at the same version `t`.  For all versions `m` and `n`, record
`(m, i)` precedes record `(n, j)` exactly when `m + t ≤ n`, and `(n, j)` precedes `(m, i)` exactly
when `n + t ≤ m`.  What `j` reads from its journal and what `i` reads from its journal are parts of
one relation. -/
theorem shared_order {j i : V} {t : ℕ} (ht : EntersAt G j i t) :
    EntersAt G i j t ∧ ∀ m n, (Precedes G (m, i) (n, j) ↔ m + t ≤ n)
      ∧ (Precedes G (n, j) (m, i) ↔ n + t ≤ m) := by
  have ht' := (entersAt_comm G j i t).mp ht
  exact ⟨ht', fun m n => ⟨precedes_iff_entersAt G ht m n, precedes_iff_entersAt G ht' n m⟩⟩

/-- If cell `i` never enters the journal of `j`, no record of `i` precedes a record of `j` and no
record of `j` precedes a record of `i`. -/
theorem not_precedes_of_absent {j i : V} (h : ∀ k, ¬ Holds G k j i) (m n : ℕ) :
    ¬ Precedes G (m, i) (n, j) ∧ ¬ Precedes G (n, j) (m, i) := by
  constructor
  · rw [precedes_iff_journal]
    exact fun hp => h _ hp.2
  · rw [precedes_iff_journal]
    exact fun hp => h _ ((holds_comm G _ _ _).mp hp.2)

/-- **The formula of the receipt order.**  Record `(m, i)` precedes record `(n, j)` exactly when a
walk joins the two cells and `m + d(i, j) ≤ n`. -/
theorem precedes_iff_dist (m n : ℕ) (i j : V) :
    Precedes G (m, i) (n, j) ↔ G.Reachable i j ∧ m + G.dist i j ≤ n := by
  rw [precedes_iff_journal, holds_iff_graph_ball, SimpleGraph.dist_comm]
  constructor
  · rintro ⟨hmn, hr, hd⟩
    exact ⟨hr.symm, by omega⟩
  · rintro ⟨hr, hd⟩
    exact ⟨by omega, hr.symm, by omega⟩

/-- **The least order that contains every read.**  Precedence is a partial order; no chain of reads
returns to its start; the version rises along every chain of reads; and every reflexive transitive
relation that contains every read contains precedence. -/
theorem precedes_least :
    IsPartialOrder (ℕ × V) (Precedes G)
      ∧ (∀ e, ¬ TransGen (Read (contact G)) e e)
      ∧ (∀ e f, TransGen (Read (contact G)) e f → e.1 < f.1)
      ∧ ∀ T : ℕ × V → ℕ × V → Prop, (∀ e, T e e) → (∀ {a b d : ℕ × V}, T a b → T b d → T a d) →
          (∀ a b, Read (contact G) a b → T a b) → ∀ a b, Precedes G a b → T a b := by
  obtain ⟨hacyc, -, hleast, hrise⟩ := OPH.PayRule.SharedOrder.causal_order (Read (contact G))
    (fun e : ℕ × V => e.1) (fun a b h => by
      obtain ⟨h1, -⟩ := h
      show a.1 < b.1
      omega)
  refine ⟨?_, hacyc, hrise, ?_⟩
  · exact
      { refl := fun _ => ReflTransGen.refl
        trans := fun _ _ _ hab hbc => hab.trans hbc
        antisymm := fun a b hab hba =>
          layerPrec_antisymm ((layerPrec_iff_reflTransGen a b).mpr hab)
            ((layerPrec_iff_reflTransGen b a).mpr hba) }
  · intro T hrefl htrans hR a b hab
    rcases reflTransGen_iff_eq_or_transGen.mp hab with h | h
    · rw [h]
      exact hrefl a
    · exact hleast T htrans hR a b h

end OPH.JournalSharedOrder

assert_no_sorry OPH.JournalSharedOrder.walk_iff_holds
assert_no_sorry OPH.JournalSharedOrder.precedes_iff_journal
assert_no_sorry OPH.JournalSharedOrder.entersAt_iff
assert_no_sorry OPH.JournalSharedOrder.entersAt_comm
assert_no_sorry OPH.JournalSharedOrder.shared_order
assert_no_sorry OPH.JournalSharedOrder.not_precedes_of_absent
assert_no_sorry OPH.JournalSharedOrder.precedes_iff_dist
assert_no_sorry OPH.JournalSharedOrder.precedes_least

#print axioms OPH.JournalSharedOrder.precedes_iff_journal
#print axioms OPH.JournalSharedOrder.entersAt_iff
#print axioms OPH.JournalSharedOrder.shared_order
#print axioms OPH.JournalSharedOrder.not_precedes_of_absent
#print axioms OPH.JournalSharedOrder.precedes_iff_dist
#print axioms OPH.JournalSharedOrder.precedes_least
