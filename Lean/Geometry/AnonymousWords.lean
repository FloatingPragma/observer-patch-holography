import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Image
import Mathlib.Logic.Equiv.Defs
import Mathlib.Logic.Equiv.Basic
import Mathlib.Data.Option.Basic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# The network from anonymous words

WHAT IS READ.  A network of homes: a type `H` of homes, each with three contact slots `Fin 3`, and
`peer x k`, the home at the other end of slot `k` of home `x`.  Every contact of a home leads to a
home of `H`, so `H` holds all contacts of its homes (a closed network, for instance a whole screen).
Each home writes a word `w0 x` about itself and its contacts: any value of a type `α`.  The paper's
`W_0` lists the three contacts in a fixed order, each with the slot at the other end; `back_rename`
reads those slots.  The words `W_j` (`word peer w0 j`) are trees: `W_0 x` is the written word, and
`W_{j+1} x` is `W_j x` followed by the words `W_j` of the three neighbours in slot order.  No home
carries a name in its words.

WHAT IS ASSUMED.  In `identify`: two finite networks `H` and `H'`; the words `W_h` of the first
tell all its homes apart; and the two networks have the same unordered family (multiset) of words
`W_{h+1}`.

WHAT IS PROVED (Proposition "The network from anonymous words" of the executable paper).
* `identify`: there is a renaming `σ : H ≃ H'` that carries every contact to the contact in the
  same slot, `peer' (σ x) k = σ (peer x k)`, and keeps every written word, `w0' (σ x) = w0 x`.
  The proof names each home by the leading part `W_h` of its word, as the paper does.
* `injective_of_family`: the words `W_h` of the second network then tell its homes apart as well.
* `word_rename`: a renaming that keeps contacts and written words keeps every word `W_j`, and
  `family_rename`: it keeps every family of words.  So the family fixes the network exactly up to
  the choice of names.
* `back_rename`: if the written word lists the slot at the other end of each contact, the renaming
  keeps those slots.
* `identify_unique`, promoted from the archive
  (`model/archived_laws/unison/proofs/receivers/interface/Interface.lean`,
  `Proofs.Interface.identify`): the one-step form.  Each home has a leading word (`L`, `R`) and
  slots of any type; a slot leads to a home or to none (`Option`).  If the leading words tell the
  homes of each network apart and the two networks show the same set of extended words (the
  leading word and, slot by slot, the leading word at the other end or none), there is exactly one
  renaming that keeps the leading words, and it carries every slot to the same slot.

For a region whose homes have contacts outside it, `identify` needs words `W_h` that also tell the
homes of the region apart from the outside homes they contact; that case is not stated here.  In
`identify_unique` a contact that leaves the region can be written as none.
-/

namespace OPH.AnonymousWords

/-- Words as trees: a written word, or a word followed by three words in slot order. -/
inductive Word (α : Type*) where
  | base : α → Word α
  | step : Word α → (Fin 3 → Word α) → Word α

variable {α : Type*}

/-- The leading part of a word: `W_j` read off `W_{j+1}`. -/
def Word.lead : Word α → Word α
  | base a => base a
  | step w _ => w

/-- The written word at the root of a tree: `W_0` read off `W_j`. -/
def Word.root : Word α → α
  | base a => a
  | step w _ => w.root

variable {H H' : Type*}

/-- The words `W_j` of the homes: `W_0` is the written word, and `W_{j+1}` is `W_j` followed by the
words `W_j` of the three neighbours in slot order. -/
def word (peer : H → Fin 3 → H) (w0 : H → α) : ℕ → H → Word α
  | 0, x => Word.base (w0 x)
  | j + 1, x => Word.step (word peer w0 j x) (fun k => word peer w0 j (peer x k))

/-- The leading part of `W_{j+1}` is `W_j`. -/
theorem lead_word (peer : H → Fin 3 → H) (w0 : H → α) (j : ℕ) (x : H) :
    (word peer w0 (j + 1) x).lead = word peer w0 j x := rfl

/-- Every word `W_j` of a home starts with the home's written word. -/
theorem root_word (peer : H → Fin 3 → H) (w0 : H → α) (j : ℕ) (x : H) :
    (word peer w0 j x).root = w0 x := by
  induction j generalizing x with
  | zero => rfl
  | succ j ih => exact ih x

/-- **A renaming keeps every word.**  If `σ` carries every contact to the contact in the same slot
and keeps every written word, the home `σ x` has the same word `W_j` as `x`, for every `j`. -/
theorem word_rename (peer : H → Fin 3 → H) (w0 : H → α) (peer' : H' → Fin 3 → H')
    (w0' : H' → α) (σ : H → H') (hp : ∀ x k, peer' (σ x) k = σ (peer x k))
    (hw : ∀ x, w0' (σ x) = w0 x) (j : ℕ) (x : H) : word peer' w0' j (σ x) = word peer w0 j x := by
  induction j generalizing x with
  | zero =>
    show Word.base (w0' (σ x)) = Word.base (w0 x)
    rw [hw]
  | succ j ih =>
    show Word.step (word peer' w0' j (σ x)) (fun k => word peer' w0' j (peer' (σ x) k)) =
      Word.step (word peer w0 j x) (fun k => word peer w0 j (peer x k))
    rw [ih x]
    congr 1
    funext k
    rw [hp, ih]

/-- **A renaming keeps every family of words.**  Networks related by a renaming that keeps contacts
and written words have the same unordered family of words `W_j`, for every `j`. -/
theorem family_rename [Fintype H] [Fintype H'] (peer : H → Fin 3 → H) (w0 : H → α)
    (peer' : H' → Fin 3 → H') (w0' : H' → α) (σ : H ≃ H')
    (hp : ∀ x k, peer' (σ x) k = σ (peer x k)) (hw : ∀ x, w0' (σ x) = w0 x) (j : ℕ) :
    Finset.univ.val.map (word peer w0 j) = Finset.univ.val.map (word peer' w0' j) := by
  have e : word peer w0 j = word peer' w0' j ∘ σ :=
    funext fun x => (word_rename peer w0 peer' w0' σ hp hw j x).symm
  have hu : Finset.univ.val.map σ = Finset.univ.val := by
    have h1 := congrArg Finset.val (Finset.map_univ_equiv σ)
    rwa [Finset.map_val, Equiv.coe_toEmbedding] at h1
  rw [e, ← Multiset.map_map, hu]

/-- **The words of the second network tell its homes apart.**  If the words `W_h` tell the homes
of the first network apart and the two networks have the same family of words `W_{h+1}`, the
words `W_h` tell the homes of the second network apart. -/
theorem injective_of_family [Fintype H] [Fintype H'] (peer : H → Fin 3 → H) (w0 : H → α)
    (peer' : H' → Fin 3 → H') (w0' : H' → α) (h : ℕ)
    (hinj : Function.Injective (word peer w0 h))
    (hfam : Finset.univ.val.map (word peer w0 (h + 1)) =
      Finset.univ.val.map (word peer' w0' (h + 1))) :
    Function.Injective (word peer' w0' h) := by
  have hA : Finset.univ.val.map (word peer w0 h) = Finset.univ.val.map (word peer' w0' h) := by
    have e := congrArg (Multiset.map Word.lead) hfam
    rw [Multiset.map_map, Multiset.map_map] at e
    exact e
  have hnd : (Finset.univ.val.map (word peer w0 h)).Nodup := Multiset.Nodup.map hinj Finset.univ.nodup
  rw [hA] at hnd
  exact fun x y e =>
    Multiset.inj_on_of_nodup_map hnd x (Finset.mem_univ_val x) y (Finset.mem_univ_val y) e

/-- **The network from anonymous words.**  If the words `W_h` tell all homes of a finite network
apart, and a second finite network has the same unordered family of words `W_{h+1}`, then there is
a renaming of the homes that carries every contact to the contact in the same slot and keeps every
written word.  The family of the words `W_{h+1}` fixes the network up to the choice of names. -/
theorem identify [Fintype H] [Fintype H'] (peer : H → Fin 3 → H) (w0 : H → α)
    (peer' : H' → Fin 3 → H') (w0' : H' → α) (h : ℕ)
    (hinj : Function.Injective (word peer w0 h))
    (hfam : Finset.univ.val.map (word peer w0 (h + 1)) =
      Finset.univ.val.map (word peer' w0' (h + 1))) :
    ∃ σ : H ≃ H', (∀ x k, peer' (σ x) k = σ (peer x k)) ∧ ∀ x, w0' (σ x) = w0 x := by
  have hA : Finset.univ.val.map (word peer w0 h) = Finset.univ.val.map (word peer' w0' h) := by
    have e := congrArg (Multiset.map Word.lead) hfam
    rw [Multiset.map_map, Multiset.map_map] at e
    exact e
  have hinj' := injective_of_family peer w0 peer' w0' h hinj hfam
  -- name each home by the leading part `W_h` of its word
  have hex : ∀ x, ∃ x', word peer' w0' h x' = word peer w0 h x := by
    intro x
    have hm : word peer w0 h x ∈ Finset.univ.val.map (word peer' w0' h) := by
      rw [← hA]
      exact Multiset.mem_map_of_mem _ (Finset.mem_univ_val x)
    obtain ⟨x', -, e⟩ := Multiset.mem_map.mp hm
    exact ⟨x', e⟩
  choose s hs using hex
  have sinj : Function.Injective s := fun x y e => hinj (by rw [← hs x, ← hs y, e])
  have ssurj : Function.Surjective s := by
    intro x'
    have hm : word peer' w0' h x' ∈ Finset.univ.val.map (word peer w0 h) := by
      rw [hA]
      exact Multiset.mem_map_of_mem _ (Finset.mem_univ_val x')
    obtain ⟨x, -, e⟩ := Multiset.mem_map.mp hm
    exact ⟨x, hinj' (by rw [hs x, e])⟩
  -- the renamed home has the same word `W_{h+1}`
  have hB : ∀ x, word peer' w0' (h + 1) (s x) = word peer w0 (h + 1) x := by
    intro x
    have hm : word peer w0 (h + 1) x ∈ Finset.univ.val.map (word peer' w0' (h + 1)) := by
      rw [← hfam]
      exact Multiset.mem_map_of_mem _ (Finset.mem_univ_val x)
    obtain ⟨x'', -, e⟩ := Multiset.mem_map.mp hm
    have e2 : word peer' w0' h x'' = word peer w0 h x := congrArg Word.lead e
    have hx : x'' = s x := hinj' (by rw [e2, hs x])
    rw [← hx]
    exact e
  refine ⟨Equiv.ofBijective s ⟨sinj, ssurj⟩, fun x k => ?_, fun x => ?_⟩
  · -- the word `W_{h+1}` lists the names of the neighbours, slot by slot
    show peer' (s x) k = s (peer x k)
    have e : Word.step (word peer' w0' h (s x)) (fun k => word peer' w0' h (peer' (s x) k)) =
        Word.step (word peer w0 h x) (fun k => word peer w0 h (peer x k)) := hB x
    have e3 : word peer' w0' h (peer' (s x) k) = word peer w0 h (peer x k) :=
      congrFun (Word.step.inj e).2 k
    apply hinj'
    rw [e3, hs]
  · show w0' (s x) = w0 x
    have e := congrArg Word.root (hs x)
    rwa [root_word, root_word] at e

/-- **The slots at the other end.**  If the written word lists, for each contact, the slot at the
other end (`back x k = slot (w0 x) k`, read in the same way in both networks), a renaming that keeps
the written words keeps those slots. -/
theorem back_rename {β : Type*} (w0 : H → α) (w0' : H' → α) (slot : α → Fin 3 → β)
    (back : H → Fin 3 → β) (back' : H' → Fin 3 → β) (hb : ∀ x k, back x k = slot (w0 x) k)
    (hb' : ∀ x k, back' x k = slot (w0' x) k) (σ : H → H') (hw : ∀ x, w0' (σ x) = w0 x)
    (x : H) (k : Fin 3) : back' (σ x) k = back x k := by
  rw [hb', hw, hb]

section OneStep

variable {V W P : Type*}

/-- One step of the words: the leading word `L x` of a home and, slot by slot, the leading word of
the home at the other end, or none where the slot leads to no home. -/
def extWord (L : V → α) (link : V → P → Option V) (x : V) : α × (P → Option α) :=
  (L x, fun s => (link x s).map L)

/-- **The network from anonymous words, one-step form.**  If the leading words tell the homes of
each of two networks apart, and the two networks show the same set of extended words, there is
exactly one renaming of the homes that keeps the leading words, and it carries every slot to the
same slot: a contact to the renamed contact, a slot that leads to no home to such a slot. -/
theorem identify_unique {L : V → α} {R : W → α}
    {link : V → P → Option V} {other : W → P → Option W}
    (hL : Function.Injective L) (hR : Function.Injective R)
    (shared : ∀ z, (∃ x, extWord L link x = z) ↔ ∃ y, extWord R other y = z) :
    ∃! e : V ≃ W, (∀ x, R (e x) = L x) ∧
      (∀ x s, (link x s).map e = other (e x) s) := by
  have find (x : V) : ∃ y, extWord R other y = extWord L link x :=
    (shared _).mp ⟨x, rfl⟩
  let f := fun x => (find x).choose
  have full (x : V) : extWord R other (f x) = extWord L link x := (find x).choose_spec
  have name (x : V) : R (f x) = L x := congrArg Prod.fst (full x)
  have inj : Function.Injective f := by
    intro x y eq
    exact hL ((name x).symm.trans ((congrArg R eq).trans (name y)))
  have surj : Function.Surjective f := by
    intro y
    obtain ⟨x, h⟩ := (shared _).mpr ⟨y, rfl⟩
    exact ⟨x, hR ((name x).trans (congrArg Prod.fst h))⟩
  let e := Equiv.ofBijective f ⟨inj, surj⟩
  refine ⟨e, ⟨name, ?_⟩, ?_⟩
  · intro x s
    apply Option.map_injective hR
    have agree : R ∘ e = L := funext name
    rw [Option.map_map, agree]
    exact (congrFun (congrArg Prod.snd (full x)) s).symm
  · intro e' he
    exact Equiv.ext fun x => hR ((he.1 x).trans (name x).symm)

end OneStep

end OPH.AnonymousWords

assert_no_sorry OPH.AnonymousWords.word_rename
assert_no_sorry OPH.AnonymousWords.family_rename
assert_no_sorry OPH.AnonymousWords.injective_of_family
assert_no_sorry OPH.AnonymousWords.identify
assert_no_sorry OPH.AnonymousWords.back_rename
assert_no_sorry OPH.AnonymousWords.identify_unique

#print axioms OPH.AnonymousWords.word_rename
#print axioms OPH.AnonymousWords.family_rename
#print axioms OPH.AnonymousWords.injective_of_family
#print axioms OPH.AnonymousWords.identify
#print axioms OPH.AnonymousWords.back_rename
#print axioms OPH.AnonymousWords.identify_unique
