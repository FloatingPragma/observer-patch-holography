import EventAlgebra.LoopClosure
import Mathlib.Combinatorics.SimpleGraph.Finite
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# The loops of a spanning tree suffice

WHAT IS READ.  The setting of `EventAlgebra/LoopClosure.lean`: a contact graph `G` on the observers
`V`, a group `K` acting on the entries `F`, carry rules `g : V → V → K` and the product `hol g w`
along a walk.  A spanning tree rooted at the observer `r` is given by a parent for every other
observer (`RootedTree`): each `v ≠ r` has a contact to `parent v`, and a depth that falls from `v`
to `parent v`.  Following parents from any observer therefore reaches `r`, so the contacts between
observers and their parents form a spanning tree; every spanning tree, rooted at `r`, arises in this
way (take as parent the next observer on the tree path to `r`).  A contact is a tree contact when
one end is the parent of the other.  The tree walk `T.walk v` runs from `r` to `v` along tree
contacts, and the loop `T.loop h` of a contact `h` from `u` to `v` goes out along the tree to `u`,
crosses the contact and returns along the tree from `v`.

WHAT IS ASSUMED.  Inverse carry rules (`Inverse G g`).  Connectedness is not assumed: the rooted
tree supplies a walk from `r` to every observer.  For the count, finitely many observers and
contacts.

WHAT IS PROVED (Theorem "A loop has to close", part (c), of the consensus paper).
* `loop_tree`: the product around the loop of a tree contact is `1`.
* `loop_reverse`: the loop of a contact crossed the other way has the inverse product, so one
  direction per contact decides both.
* `tree_loops_suffice`: if the loops of the contacts outside the tree fix the entry `f`, every loop
  at `r` fixes it.  `tree_loops_suffice_edges` states the same with one tested loop per contact
  outside the tree, and `tree_loops_trivial` the group form (every loop gives `1`).
* `card_nonTree`: there are `|E| - |V| + 1` contacts outside the tree
  (`#(E \ tree) + |V| = |E| + 1`).
-/

namespace OPH.TreeLoops

open SimpleGraph OPH.LoopClosure

variable {V K F : Type*} {G : SimpleGraph V} [Group K] [MulAction K F] [DecidableEq V]

/-- A spanning tree of `G` rooted at `r`: every observer `v ≠ r` has a contact to its parent, and
the depth falls from `v` to its parent. -/
structure RootedTree (G : SimpleGraph V) (r : V) where
  /-- The parent of an observer, the next observer on its tree path to `r`. -/
  parent : V → V
  /-- The depth of an observer in the tree. -/
  depth : V → ℕ
  adj : ∀ v, v ≠ r → G.Adj (parent v) v
  lt : ∀ v, v ≠ r → depth (parent v) < depth v

variable {r : V}

/-- The tree walk from `r` to `v`: the tree walk to the parent of `v`, then the contact to `v`. -/
def RootedTree.walk (T : RootedTree G r) (v : V) : G.Walk r v :=
  if h : v = r then (Walk.nil : G.Walk r r).copy rfl h.symm
  else (T.walk (T.parent v)).concat (T.adj v h)
termination_by T.depth v
decreasing_by exact T.lt v h

/-- A tree contact: one end is the parent of the other. -/
def RootedTree.IsTreeContact (T : RootedTree G r) (u v : V) : Prop :=
  (v ≠ r ∧ u = T.parent v) ∨ (u ≠ r ∧ v = T.parent u)

/-- The loop of the contact `h` from `u` to `v`: out along the tree to `u`, across the contact,
back along the tree from `v`. -/
def RootedTree.loop (T : RootedTree G r) {u v : V} (h : G.Adj u v) : G.Walk r r :=
  (T.walk u).append (Walk.cons h (T.walk v).reverse)

variable (g : V → V → K)

omit [DecidableEq V] in
/-- Renaming the ends of a walk along equalities does not change the product along it. -/
theorem hol_copy {u v u' v' : V} (p : G.Walk u v) (hu : u = u') (hv : v = v') :
    hol g (p.copy hu hv) = hol g p := by
  subst hu
  subst hv
  rfl

/-- The tree walk to `r` carries nothing: its product is `1`. -/
theorem RootedTree.hol_walk_root (T : RootedTree G r) : hol g (T.walk r) = 1 := by
  rw [RootedTree.walk, dif_pos rfl, hol_copy]
  rfl

/-- The tree walk to `v ≠ r` is the tree walk to its parent followed by one contact. -/
theorem RootedTree.hol_walk_parent (T : RootedTree G r) {v : V} (h : v ≠ r) :
    hol g (T.walk v) = g v (T.parent v) * hol g (T.walk (T.parent v)) := by
  conv_lhs => rw [RootedTree.walk, dif_neg h]
  rw [hol_concat]

/-- The product around the loop of the contact from `u` to `v`. -/
theorem hol_loop (hg : Inverse G g) (T : RootedTree G r) {u v : V} (h : G.Adj u v) :
    hol g (T.loop h) = (hol g (T.walk v))⁻¹ * g v u * hol g (T.walk u) := by
  rw [RootedTree.loop, hol_append]
  show (hol g (T.walk v).reverse * g v u) * hol g (T.walk u) = _
  rw [hol_reverse g hg]

/-- Across a tree contact from `u` to `v`, the tree walk to `v` is the tree walk to `u` and the
contact. -/
theorem tree_step (hg : Inverse G g) (T : RootedTree G r) {u v : V} (h : G.Adj u v)
    (ht : T.IsTreeContact u v) : hol g (T.walk v) = g v u * hol g (T.walk u) := by
  rcases ht with ⟨hv, rfl⟩ | ⟨hu, rfl⟩
  · exact T.hol_walk_parent g hv
  · rw [T.hol_walk_parent g hu, hg (T.parent u) u h.symm, inv_mul_cancel_left]

/-- **The factor of a tree contact is `1`.**  The product around the loop of a tree contact is
`1`. -/
theorem loop_tree (hg : Inverse G g) (T : RootedTree G r) {u v : V} (h : G.Adj u v)
    (ht : T.IsTreeContact u v) : hol g (T.loop h) = 1 := by
  rw [hol_loop g hg, tree_step g hg T h ht]
  group

/-- **One direction per contact decides both.**  The loop of a contact crossed the other way has
the inverse product. -/
theorem loop_reverse (hg : Inverse G g) (T : RootedTree G r) {u v : V} (h : G.Adj u v) :
    hol g (T.loop h.symm) = (hol g (T.loop h))⁻¹ := by
  rw [hol_loop g hg, hol_loop g hg, hg u v h]
  group

/-- If the loops of the contacts outside the tree fix `f`, then across every contact from `u` to
`v` the tree products carry `f` consistently. -/
theorem edge_step (hg : Inverse G g) (T : RootedTree G r) {f : F}
    (hfund : ∀ u v (h : G.Adj u v), ¬ T.IsTreeContact u v → hol g (T.loop h) • f = f)
    {u v : V} (h : G.Adj u v) :
    g v u • (hol g (T.walk u) • f) = hol g (T.walk v) • f := by
  by_cases ht : T.IsTreeContact u v
  · rw [tree_step g hg T h ht, mul_smul]
  · have e := hfund u v h ht
    rw [hol_loop g hg, mul_assoc, mul_smul, inv_smul_eq_iff, mul_smul] at e
    exact e

/-- Along every walk from `a` to `b`, the product carries the tree image of `f` at `a` to the tree
image of `f` at `b`. -/
theorem transport_tree (hg : Inverse G g) (T : RootedTree G r) {f : F}
    (hfund : ∀ u v (h : G.Adj u v), ¬ T.IsTreeContact u v → hol g (T.loop h) • f = f) :
    ∀ {a b : V} (p : G.Walk a b), hol g p • (hol g (T.walk a) • f) = hol g (T.walk b) • f
  | _, _, .nil => one_smul K _
  | a, _, @Walk.cons _ _ _ m _ h p => by
    show (hol g p * g m a) • (hol g (T.walk a) • f) = _
    rw [mul_smul, edge_step g hg T hfund h, transport_tree hg T hfund p]

/-- **A loop has to close, part (c).**  With inverse carry rules and a spanning tree rooted at `r`,
if the loop of every contact outside the tree fixes the entry `f`, then every loop at `r` fixes
`f`. -/
theorem tree_loops_suffice (hg : Inverse G g) (T : RootedTree G r) (f : F)
    (hfund : ∀ u v (h : G.Adj u v), ¬ T.IsTreeContact u v → hol g (T.loop h) • f = f)
    (w : G.Walk r r) : hol g w • f = f := by
  have e := transport_tree g hg T hfund w
  rwa [T.hol_walk_root g, one_smul] at e

/-- **The group form.**  If the loop of every contact outside the tree gives `1`, every loop at `r`
gives `1`. -/
theorem tree_loops_trivial (hg : Inverse G g) (T : RootedTree G r)
    (hfund : ∀ u v (h : G.Adj u v), ¬ T.IsTreeContact u v → hol g (T.loop h) = 1)
    (w : G.Walk r r) : hol g w = 1 := by
  have e := tree_loops_suffice (F := K) g hg T 1
    (fun u v h ht => by rw [hfund u v h ht, one_smul]) w
  rwa [smul_eq_mul, mul_one] at e

section Count

variable [Fintype V]

/-- The contacts of the tree, one for each observer other than `r`. -/
def RootedTree.treeEdges (T : RootedTree G r) : Finset (Sym2 V) :=
  (Finset.univ.filter (fun v => v ≠ r)).image (fun v => s(T.parent v, v))

omit [Group K] [MulAction K F] in
/-- A contact is listed among the contacts of the tree exactly when one end is the parent of the
other. -/
theorem RootedTree.mem_treeEdges (T : RootedTree G r) {u v : V} :
    s(u, v) ∈ T.treeEdges ↔ T.IsTreeContact u v := by
  simp only [RootedTree.treeEdges, Finset.mem_image, Finset.mem_filter, Finset.mem_univ,
    true_and, Sym2.eq_iff, RootedTree.IsTreeContact]
  constructor
  · rintro ⟨w, hw, ⟨h1, h2⟩ | ⟨h1, h2⟩⟩
    · subst h2
      exact Or.inl ⟨hw, h1.symm⟩
    · subst h2
      exact Or.inr ⟨hw, h1.symm⟩
  · rintro (⟨hv, rfl⟩ | ⟨hu, rfl⟩)
    · exact ⟨v, hv, Or.inl ⟨rfl, rfl⟩⟩
    · exact ⟨u, hu, Or.inr ⟨rfl, rfl⟩⟩

omit [Group K] [MulAction K F] in
/-- A spanning tree has one contact fewer than there are observers. -/
theorem RootedTree.card_treeEdges (T : RootedTree G r) :
    T.treeEdges.card + 1 = Fintype.card V := by
  rw [RootedTree.treeEdges, Finset.card_image_of_injOn]
  · rw [Finset.filter_ne', Finset.card_erase_of_mem (Finset.mem_univ r), Finset.card_univ]
    have : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨r⟩
    omega
  · intro v hv w hw e
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_univ, true_and] at hv hw
    rcases Sym2.eq_iff.mp e with ⟨_, h2⟩ | ⟨h1, h2⟩
    · exact h2
    · exfalso
      have a := T.lt v hv
      have b := T.lt w hw
      rw [h1] at a
      rw [← h2] at b
      omega

omit [Group K] [MulAction K F] in
/-- **The count.**  There are `|E| - |V| + 1` contacts outside a spanning tree. -/
theorem RootedTree.card_nonTree [Fintype G.edgeSet] (T : RootedTree G r) :
    (G.edgeFinset \ T.treeEdges).card + Fintype.card V = G.edgeFinset.card + 1 := by
  have hsub : T.treeEdges ⊆ G.edgeFinset := by
    intro e he
    simp only [RootedTree.treeEdges, Finset.mem_image, Finset.mem_filter, Finset.mem_univ,
      true_and] at he
    obtain ⟨v, hv, rfl⟩ := he
    rw [SimpleGraph.mem_edgeFinset, SimpleGraph.mem_edgeSet]
    exact T.adj v hv
  rw [Finset.card_sdiff_of_subset hsub]
  have h1 := T.card_treeEdges
  have h2 := Finset.card_le_card hsub
  omega

/-- **A loop has to close, part (c), with one loop per contact.**  If, for each of the
`|E| - |V| + 1` contacts outside the tree, the loop through it in one direction fixes the entry `f`,
every loop at `r` fixes `f`. -/
theorem tree_loops_suffice_edges [Fintype G.edgeSet] (hg : Inverse G g) (T : RootedTree G r)
    (f : F)
    (hfund : ∀ e ∈ G.edgeFinset \ T.treeEdges,
      ∃ u v, ∃ h : G.Adj u v, e = s(u, v) ∧ hol g (T.loop h) • f = f)
    (w : G.Walk r r) : hol g w • f = f := by
  refine tree_loops_suffice g hg T f (fun u v h ht => ?_) w
  have he : s(u, v) ∈ G.edgeFinset \ T.treeEdges := by
    rw [Finset.mem_sdiff, SimpleGraph.mem_edgeFinset, T.mem_treeEdges]
    exact ⟨h, ht⟩
  obtain ⟨u', v', h', e, hf⟩ := hfund _ he
  rcases Sym2.eq_iff.mp e with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · exact hf
  · have hr : hol g (T.loop h) = (hol g (T.loop h'))⁻¹ := loop_reverse g hg T h'
    rw [hr, inv_smul_eq_iff, hf]

end Count

end OPH.TreeLoops

assert_no_sorry OPH.TreeLoops.loop_tree
assert_no_sorry OPH.TreeLoops.loop_reverse
assert_no_sorry OPH.TreeLoops.tree_loops_suffice
assert_no_sorry OPH.TreeLoops.tree_loops_trivial
assert_no_sorry OPH.TreeLoops.RootedTree.card_nonTree
assert_no_sorry OPH.TreeLoops.tree_loops_suffice_edges

#print axioms OPH.TreeLoops.loop_tree
#print axioms OPH.TreeLoops.loop_reverse
#print axioms OPH.TreeLoops.tree_loops_suffice
#print axioms OPH.TreeLoops.tree_loops_trivial
#print axioms OPH.TreeLoops.RootedTree.card_nonTree
#print axioms OPH.TreeLoops.tree_loops_suffice_edges
