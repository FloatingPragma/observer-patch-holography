import Geometry.JournalSharedOrder
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A count between two neighbours

WHAT IS READ.  A contact graph `G` on the homes `V`: any simple graph, with no placement and no
assumption of connectedness.  For one fixed receiver, each home has a count: in `bracket` any
whole number `c v`; in `bracket_dist` the number of contacts `G.dist v r` to the receiver `r`; in
`bracket_entersAt` the version at which the receiver enters the journal of the home
(`EntersAt` of `Geometry/JournalSharedOrder.lean`).

WHAT IS ASSUMED.  In `bracket`, that the counts of two neighbours differ by at most one
(`c u ≤ c v + 1` for every contact `u`–`v`).  In `bracket_dist` and `bracket_entersAt` this bound
is proved (`dist_step`), not assumed.

WHAT IS PROVED (Lemma "A count between two neighbours" of the executable paper).
* `bracket_home`, promoted from the archive (`model/archived_laws/unison/proofs/diamonds/Diamonds.lean`,
  `OPHDiamonds.bracket_home`): the arithmetic of the proof, `x ≤ ℓ + 1` and `ℓ + 2 ≤ x + 1` give
  `x = ℓ + 1`.
* `bracket`: if two neighbours of a home have counts `ℓ` and `ℓ + 2`, the home has count `ℓ + 1`.
* `dist_step`: across one contact the number of contacts to a receiver grows by at most one.
* `bracket_dist`: the lemma for numbers of contacts.
* `bracket_entersAt`: the lemma for journals.  If the receiver enters the journals of two
  neighbours of a home at versions `ℓ` and `ℓ + 2`, it enters the journal of the home at version
  `ℓ + 1`.  So the home's count is read from the records of its neighbours.

A version is a work index of the journals, no time of any observer.
-/

namespace OPH.CountBracket

open OPH.JournalSharedOrder

/-- **Two reports two counts apart force the middle one.**  A count `x` with `x ≤ lo + 1` and
`hi ≤ x + 1`, where `hi = lo + 2`, is `lo + 1`. -/
theorem bracket_home (lo x hi : ℕ) (left : x ≤ lo + 1) (right : hi ≤ x + 1)
    (split : hi = lo + 2) : x = lo + 1 := by
  omega

variable {V : Type*} (G : SimpleGraph V)

/-- **A count between two neighbours.**  If the counts of two neighbouring homes never differ by
more than one, and two neighbours `u` and `w` of the home `h` have counts `ℓ` and `ℓ + 2`, then the
home has count `ℓ + 1`. -/
theorem bracket (c : V → ℕ) (hc : ∀ u v, G.Adj u v → c u ≤ c v + 1) {h u w : V} {ℓ : ℕ}
    (hu : G.Adj h u) (hw : G.Adj h w) (cu : c u = ℓ) (cw : c w = ℓ + 2) : c h = ℓ + 1 := by
  have h1 := hc h u hu
  have h2 := hc w h hw.symm
  exact bracket_home ℓ (c h) (c w) (cu ▸ h1) h2 cw

/-- **Neighbours differ by at most one contact.**  If homes `u` and `v` are neighbours, the number of
contacts from `u` to the receiver `r` is at most one more than the number from `v`. -/
theorem dist_step {u v : V} (huv : G.Adj u v) (r : V) : G.dist u r ≤ G.dist v r + 1 := by
  have e := huv.reachable.dist_triangle_left r
  rw [SimpleGraph.dist_eq_one_iff_adj.mpr huv] at e
  omega

/-- **The lemma for numbers of contacts.**  If two neighbours of the home `h` are `ℓ` and `ℓ + 2`
contacts from the receiver `r`, the home is `ℓ + 1` contacts from it. -/
theorem bracket_dist (r : V) {h u w : V} {ℓ : ℕ} (hu : G.Adj h u) (hw : G.Adj h w)
    (du : G.dist u r = ℓ) (dw : G.dist w r = ℓ + 2) : G.dist h r = ℓ + 1 :=
  bracket G (fun v => G.dist v r) (fun _ _ e => dist_step G e r) hu hw du dw

/-- **The lemma for journals.**  If the receiver `r` enters the journals of two neighbours of the
home `h` at versions `ℓ` and `ℓ + 2`, it enters the journal of the home at version `ℓ + 1`. -/
theorem bracket_entersAt {r h u w : V} {ℓ : ℕ} (hu : G.Adj h u) (hw : G.Adj h w)
    (eu : EntersAt G u r ℓ) (ew : EntersAt G w r (ℓ + 2)) : EntersAt G h r (ℓ + 1) := by
  rw [entersAt_iff] at eu ew ⊢
  exact ⟨hu.reachable.trans eu.1, bracket_dist G r hu hw eu.2 ew.2⟩

end OPH.CountBracket

assert_no_sorry OPH.CountBracket.bracket_home
assert_no_sorry OPH.CountBracket.bracket
assert_no_sorry OPH.CountBracket.dist_step
assert_no_sorry OPH.CountBracket.bracket_dist
assert_no_sorry OPH.CountBracket.bracket_entersAt

#print axioms OPH.CountBracket.bracket_home
#print axioms OPH.CountBracket.bracket
#print axioms OPH.CountBracket.dist_step
#print axioms OPH.CountBracket.bracket_dist
#print axioms OPH.CountBracket.bracket_entersAt
