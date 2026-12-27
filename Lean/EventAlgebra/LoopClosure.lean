import Mathlib.Combinatorics.SimpleGraph.Connectivity.Connected
import Mathlib.Combinatorics.SimpleGraph.Walks.Operations
import Mathlib.Algebra.Group.Action.Basic
import Mathlib.Tactic.Group
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A loop has to close, and private names are gauge freedom

WHAT IS READ.  A contact graph `G` on the observers `V`, a group `K` that acts on a set `F` of
possible entries, and carry rules `g : V → V → K`: across a contact from `u` to `v` the entry `f` of
`u` reads as `g v u • f` at `v`.  An assignment `x : V → F` of entries is agreed (`Agreed g x`) when
`x v = g v u • x u` across every contact.  For a walk `w = (v₀, v₁, …, vₙ)` along contacts,
`hol g w = g vₙ vₙ₋₁ ⋯ g v₂ v₁ * g v₁ v₀` is the product of the carry rules along it.  A loop at `r`
is a walk from `r` to `r`.

WHAT IS ASSUMED.  Each statement names its hypotheses: `Inverse g` (`g u v = (g v u)⁻¹` across every
contact), connectedness of `G`, a nonempty set of entries and a free action where used.

WHAT IS PROVED.
* `transport`, `agreed_transport`: along a walk whose contacts agree, the end entry is the
  product along the walk applied to the first entry.
* `defect` (Corollary "What repair cannot remove"): if no entry is fixed by the product around a
  loop, every assignment disagrees across at least one contact of the loop.
* `agreed_root_bijective` (Theorem "A loop has to close", part (a)): on a connected graph,
  sending `x` to `x r` matches the agreed assignments one to one with the entries fixed by the
  product around every loop at `r`.
* `exists_agreed_iff` (part (b)): if no element of `K` other than `1` fixes an entry and some entry
  exists, an agreed assignment exists exactly when the product around every loop at `r` is `1`.
* `renaming_of_loops` (Theorem "What a change of names can hide", part (b)): if two systems of
  carry rules on a connected graph satisfy `hol g' w = k * hol g w * k⁻¹` for every loop `w` at `r`,
  a renaming `h : V → K` with `h r = k` turns `g` into `g'`: `g' v u = h v * g v u * (h u)⁻¹` across
  every contact.

Part (c) of the theorem on loops (the loops of a spanning tree suffice) is proved in
`EventAlgebra/TreeLoops.lean`.
-/

namespace OPH.LoopClosure

open SimpleGraph

variable {V K F : Type*} {G : SimpleGraph V} [Group K] [MulAction K F]

/-- The product of the carry rules along a walk: for `w = (v₀, v₁, …, vₙ)` it is
`g vₙ vₙ₋₁ ⋯ g v₂ v₁ * g v₁ v₀`. -/
def hol (g : V → V → K) : {u v : V} → G.Walk u v → K
  | _, _, .nil => 1
  | u, _, @Walk.cons _ _ _ m _ _ p => hol g p * g m u

/-- Carry rules are inverse across every contact: `g u v = (g v u)⁻¹`. -/
def Inverse (G : SimpleGraph V) (g : V → V → K) : Prop := ∀ u v, G.Adj u v → g u v = (g v u)⁻¹

/-- The assignment `x` is agreed: across every contact from `u` to `v`, `x v = g v u • x u`. -/
def Agreed (G : SimpleGraph V) (g : V → V → K) (x : V → F) : Prop :=
  ∀ u v, G.Adj u v → x v = g v u • x u

variable (g : V → V → K)

/-- The product along two walks one after the other. -/
theorem hol_append : ∀ {u v w : V} (p : G.Walk u v) (q : G.Walk v w),
    hol g (p.append q) = hol g q * hol g p
  | _, _, _, .nil, q => (mul_one _).symm
  | u, _, _, @Walk.cons _ _ _ m _ _ p, q => by
    show hol g (p.append q) * g m u = hol g q * (hol g p * g m u)
    rw [hol_append p q, mul_assoc]

/-- The product along a walk extended by one contact. -/
theorem hol_concat {u v w : V} (p : G.Walk u v) (h : G.Adj v w) :
    hol g (p.concat h) = g w v * hol g p := by
  rw [Walk.concat_eq_append, hol_append]
  show (1 * g w v) * hol g p = g w v * hol g p
  rw [one_mul]

/-- With inverse carry rules, the product along the reversed walk is the inverse. -/
theorem hol_reverse (hg : Inverse G g) : ∀ {u v : V} (p : G.Walk u v),
    hol g p.reverse = (hol g p)⁻¹
  | _, _, .nil => inv_one.symm
  | u, _, @Walk.cons _ _ _ m _ h p => by
    rw [Walk.reverse_cons, hol_append, hol_reverse hg p]
    show (1 * g u m) * (hol g p)⁻¹ = (hol g p * g m u)⁻¹
    rw [one_mul, hg u m h, mul_inv_rev]

/-- **Transport along a walk.**  If every contact of the walk `p` from `u` to `v` agrees, the entry
at `v` is the product along `p` applied to the entry at `u`. -/
theorem transport (x : V → F) : ∀ {u v : V} (p : G.Walk u v),
    (∀ d ∈ p.darts, x d.snd = g d.snd d.fst • x d.fst) → x v = hol g p • x u
  | _, _, .nil, _ => (one_smul K _).symm
  | u, _, @Walk.cons _ _ _ m _ h p, hd => by
    rw [Walk.darts_cons] at hd
    have h1 : x m = g m u • x u := hd _ List.mem_cons_self
    have h2 := transport x p (fun d hd' => hd d (List.mem_cons_of_mem _ hd'))
    show _ = (hol g p * g m u) • x u
    rw [mul_smul, ← h1, h2]

/-- In an agreed assignment the entry at the end of a walk is the product along it applied to the
entry at the start. -/
theorem agreed_transport {x : V → F} (hx : Agreed G g x) {u v : V} (p : G.Walk u v) :
    x v = hol g p • x u :=
  transport g x p (fun d _ => hx _ _ d.adj)

/-- In an agreed assignment the product around every loop at `r` fixes the entry at `r`. -/
theorem agreed_loop {x : V → F} (hx : Agreed G g x) {r : V} (p : G.Walk r r) :
    hol g p • x r = x r :=
  (agreed_transport g hx p).symm

/-- **What repair cannot remove.**  If the product around the loop `p` fixes no entry, then in every
assignment at least one contact of `p` disagrees. -/
theorem defect {r : V} (p : G.Walk r r) (hp : ∀ f : F, hol g p • f ≠ f) (x : V → F) :
    ∃ d ∈ p.darts, x d.snd ≠ g d.snd d.fst • x d.fst := by
  by_contra hne
  exact hp (x r) (transport g x p (fun d hd => by
    by_contra hc
    exact hne ⟨d, hd, hc⟩)).symm

/-- On a connected graph an agreed assignment is fixed by its entry at `r`. -/
theorem agreed_eq_of_root (hG : G.Connected) {x y : V → F} (hx : Agreed G g x) (hy : Agreed G g y)
    {r : V} (hr : x r = y r) : x = y := by
  funext v
  obtain ⟨p⟩ := hG.preconnected r v
  rw [agreed_transport g hx p, agreed_transport g hy p, hr]

/-- Two walks from `r` to `v` carry an entry fixed by every loop at `r` to the same entry. -/
theorem walk_indep (hg : Inverse G g) {r v : V} {f : F} (hf : ∀ p : G.Walk r r, hol g p • f = f)
    (p q : G.Walk r v) : hol g p • f = hol g q • f := by
  have h := hf (q.append p.reverse)
  rw [hol_append, hol_reverse g hg, mul_smul, inv_smul_eq_iff] at h
  exact h.symm

/-- An entry fixed by every loop at `r` extends to an agreed assignment on a connected graph. -/
theorem exists_agreed (hG : G.Connected) (hg : Inverse G g) {r : V} {f : F}
    (hf : ∀ p : G.Walk r r, hol g p • f = f) : ∃ x : V → F, Agreed G g x ∧ x r = f := by
  let t : ∀ v, G.Walk r v := fun v => (hG.preconnected r v).some
  refine ⟨fun v => hol g (t v) • f, fun u v h => ?_, hf (t r)⟩
  show hol g (t v) • f = g v u • hol g (t u) • f
  rw [← mul_smul, ← hol_concat g (t u) h]
  exact walk_indep g hg hf _ _

/-- **A loop has to close, part (a).**  On a connected graph with inverse carry rules, sending `x` to
`x r` matches the agreed assignments one to one with the entries fixed by the product around every
loop at `r`. -/
theorem agreed_root_bijective (hG : G.Connected) (hg : Inverse G g) (r : V) :
    Function.Bijective (fun x : {x : V → F // Agreed G g x} =>
      (⟨x.1 r, fun p => agreed_loop g x.2 p⟩ : {f : F // ∀ p : G.Walk r r, hol g p • f = f})) := by
  constructor
  · intro x y hxy
    exact Subtype.ext (agreed_eq_of_root g hG x.2 y.2 (congrArg Subtype.val hxy))
  · intro f
    obtain ⟨x, hx, hxr⟩ := exists_agreed g hG hg f.2
    exact ⟨⟨x, hx⟩, Subtype.ext hxr⟩

/-- **A loop has to close, part (b).**  On a connected graph with inverse carry rules, if some entry
exists and no element of `K` other than `1` fixes an entry, an agreed assignment exists exactly when
the product around every loop at `r` is `1`. -/
theorem exists_agreed_iff [Nonempty F] (hG : G.Connected) (hg : Inverse G g)
    (hfree : ∀ (k : K) (f : F), k • f = f → k = 1) (r : V) :
    (∃ x : V → F, Agreed G g x) ↔ ∀ p : G.Walk r r, hol g p = 1 := by
  constructor
  · rintro ⟨x, hx⟩ p
    exact hfree _ _ (agreed_loop g hx p)
  · intro h
    obtain ⟨x, hx, -⟩ := exists_agreed g hG hg (f := Classical.arbitrary F)
      (fun p => by rw [h p, one_smul])
    exact ⟨x, hx⟩

/-- **What a change of names can hide, part (b).**  Let `g` and `g'` be inverse carry rules on a
connected graph, and let one `k ∈ K` satisfy `hol g' w = k * hol g w * k⁻¹` for every loop `w` at
`r`.  Then a renaming `h : V → K` with `h r = k` turns `g` into `g'`:
`g' v u = h v * g v u * (h u)⁻¹` across every contact. -/
theorem renaming_of_loops (g' : V → V → K) (hG : G.Connected) (hg : Inverse G g)
    (hg' : Inverse G g') {r : V} {k : K}
    (hk : ∀ p : G.Walk r r, hol g' p = k * hol g p * k⁻¹) :
    ∃ h : V → K, h r = k ∧ ∀ u v, G.Adj u v → g' v u = h v * g v u * (h u)⁻¹ := by
  -- the renaming does not depend on the walk from `r`
  have indep : ∀ {v : V} (p q : G.Walk r v),
      hol g' p * k * (hol g p)⁻¹ = hol g' q * k * (hol g q)⁻¹ := by
    intro v p q
    have h := hk (q.append p.reverse)
    rw [hol_append, hol_append, hol_reverse g hg, hol_reverse g' hg'] at h
    have hb : hol g' q = hol g' p * (k * ((hol g p)⁻¹ * hol g q) * k⁻¹) := by
      rw [← h]
      group
    rw [hb]
    group
  let t : ∀ v, G.Walk r v := fun v => (hG.preconnected r v).some
  refine ⟨fun v => hol g' (t v) * k * (hol g (t v))⁻¹, ?_, fun u v hadj => ?_⟩
  · show hol g' (t r) * k * (hol g (t r))⁻¹ = k
    rw [hk (t r)]
    group
  · show g' v u = hol g' (t v) * k * (hol g (t v))⁻¹ * g v u * (hol g' (t u) * k * (hol g (t u))⁻¹)⁻¹
    rw [indep (t v) ((t u).concat hadj), hol_concat, hol_concat]
    group

end OPH.LoopClosure

assert_no_sorry OPH.LoopClosure.transport
assert_no_sorry OPH.LoopClosure.defect
assert_no_sorry OPH.LoopClosure.agreed_root_bijective
assert_no_sorry OPH.LoopClosure.exists_agreed_iff
assert_no_sorry OPH.LoopClosure.renaming_of_loops

#print axioms OPH.LoopClosure.defect
#print axioms OPH.LoopClosure.agreed_root_bijective
#print axioms OPH.LoopClosure.exists_agreed_iff
#print axioms OPH.LoopClosure.renaming_of_loops
