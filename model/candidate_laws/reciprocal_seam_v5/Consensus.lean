import ObservableNormalForms.ObserverConfluence

/-!
# Consensus of the records in the reciprocal seam law

`Journal` treats the home journals and `Pass` the paired reports of the contacts. Both
hold for every finite set of owners and every legal order of service.

## The home journals

Every owner publishes immutable versions of a table of home readings. Version zero
holds its own first reading. Version `r + 1` keeps version `r` and admits each unseen
origin once, from the first enrolled peer in native slot order whose version `r` holds
it. The entry keeps the reading, the admitting version and the supplying peer. An owner
publishes when the next version would add an origin and every enrolled peer has reached
the same version or sealed. `Consistent` is a comparison between neighbours. It asks
that enrolled peers hold the same origins with the same readings.

The theorems hold for every finite set of owners, every symmetric enrollment and every
table of home readings. They use no order of service.
-/

namespace ReciprocalSeamV5.Journal

open ObservableNormalForms Relation

variable {V L : Type*}

/-- Origins within `r` enrolled links. -/
def Reach (peers : V → List V) : ℕ → V → V → Prop
  | 0, i, o => o = i
  | r + 1, i, o => Reach peers r i o ∨ ∃ k ∈ peers i, Reach peers r k o

section Routes

variable {peers : V → List V}

theorem reach_mono {r s : ℕ} (h : r ≤ s) {i o : V} (k : Reach peers r i o) :
    Reach peers s i o := by
  induction h with
  | refl => exact k
  | step _ ih => exact .inl ih

/-- The last link of a route can be split off at the far end. -/
theorem far_end {r : ℕ} {i o : V} (h : Reach peers (r + 1) i o) :
    Reach peers r i o ∨ ∃ p, Reach peers r i p ∧ o ∈ peers p := by
  induction r generalizing i with
  | zero =>
    rcases h with h | ⟨k, hk, rfl⟩
    · exact .inl h
    · exact .inr ⟨i, rfl, hk⟩
  | succ r ih =>
    rcases h with h | ⟨k, hk, h⟩
    · exact .inl h
    · rcases ih h with h | ⟨p, hp, ho⟩
      · exact .inl (.inr ⟨k, hk, h⟩)
      · exact .inr ⟨p, .inr ⟨k, hk, hp⟩, ho⟩

theorem near_end {r : ℕ} {i o p : V} (h : Reach peers r i p) (ho : o ∈ peers p) :
    Reach peers (r + 1) i o := by
  induction r generalizing i with
  | zero => exact .inr ⟨o, (show p = i from h) ▸ ho, rfl⟩
  | succ r ih =>
    rcases h with h | ⟨k, hk, h⟩
    · exact .inl (ih h)
    · exact .inr ⟨k, hk, ih h⟩

end Routes

structure Entry (V L : Type*) where
  reading : L
  version : ℕ
  supplier : Option V

variable [DecidableEq V]

/-- The table that owner `i` holds at a version, by origin. -/
def table (peers : V → List V) (home : V → L) : ℕ → V → V → Option (Entry V L)
  | 0, i, o => if o = i then some ⟨home i, 0, none⟩ else none
  | r + 1, i, o => (table peers home r i o).or ((peers i).findSome? fun k =>
      (table peers home r k o).map fun e => ⟨e.reading, r + 1, some k⟩)

variable {peers : V → List V} {home : V → L}

theorem known_iff (r : ℕ) (i o : V) :
    (table peers home r i o).isSome ↔ Reach peers r i o := by
  induction r generalizing i with
  | zero => by_cases h : o = i <;> simp [table, Reach, h]
  | succ r ih => simp [table, Reach, Option.isSome_or, List.findSome?_isSome_iff, ih]

theorem unknown_iff (r : ℕ) (i o : V) :
    table peers home r i o = none ↔ ¬ Reach peers r i o := by
  rw [← known_iff (home := home), Option.not_isSome_iff_eq_none]

/-- An owner holds the origin's own first reading or nothing. -/
theorem reading_true {r : ℕ} {i o : V} {e : Entry V L}
    (h : table peers home r i o = some e) : e.reading = home o := by
  induction r generalizing i e with
  | zero =>
    by_cases ho : o = i
    · subst ho
      simp only [table, if_true, Option.some.injEq] at h
      rw [← h]
    · simp [table, ho] at h
  | succ r ih =>
    rw [table, Option.or_eq_some_iff] at h
    rcases h with h | ⟨_, h⟩
    · exact ih h
    · obtain ⟨k, _, hk⟩ := List.exists_of_findSome?_eq_some h
      obtain ⟨d, hd, rfl⟩ := Option.map_eq_some_iff.mp hk
      exact (ih hd : d.reading = home o)

theorem keeps {r : ℕ} {i o : V} {e : Entry V L} (h : table peers home r i o = some e) :
    table peers home (r + 1) i o = some e := by simp [table, h]

/-- The next version adds nothing. -/
def Sealed (peers : V → List V) (home : V → L) (r : ℕ) (i : V) : Prop :=
  table peers home (r + 1) i = table peers home r i

theorem sealed_iff (r : ℕ) (i : V) :
    Sealed peers home r i ↔ ∀ o, Reach peers (r + 1) i o → Reach peers r i o := by
  constructor
  · intro h o
    rw [← known_iff (home := home), ← known_iff (home := home), h]
    exact id
  · intro h
    funext o
    cases k : table peers home r i o with
    | some e => exact keeps k
    | none => exact (unknown_iff _ _ _).mpr fun hr => (unknown_iff _ _ _).mp k (h o hr)

/-- One empty update is final, so a sealed version answers every later request. -/
theorem sealed_forever {r s : ℕ} (hrs : r ≤ s) {i : V} (h : Sealed peers home r i) :
    table peers home s i = table peers home r i := by
  suffices ∀ m, Sealed peers home (r + m) i ∧
      table peers home (r + m) i = table peers home r i by
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hrs
    exact (this m).2
  intro m
  induction m with
  | zero => exact ⟨h, rfl⟩
  | succ m ih =>
    refine ⟨(sealed_iff _ _).mpr fun o ho => ?_, ih.1.trans ih.2⟩
    rcases far_end ho with ho | ⟨p, hp, ho⟩
    · exact ho
    · exact near_end ((sealed_iff _ _).mp ih.1 p hp) ho

/-- Home readings with the version each owner has published. -/
abbrev State (V L : Type*) := (V → L) × (V → ℕ)

def held (peers : V → List V) (x : State V L) (i : V) : V → Option (Entry V L) :=
  table peers x.1 (x.2 i) i

def Ready (peers : V → List V) (x : State V L) (i : V) : Prop :=
  ¬ Sealed peers x.1 (x.2 i) i ∧
    ∀ k ∈ peers i, x.2 i ≤ x.2 k ∨ Sealed peers x.1 (x.2 k) k

def publish (x : State V L) (i : V) : State V L :=
  (x.1, Function.update x.2 i (x.2 i + 1))

def Step (peers : V → List V) (x y : State V L) : Prop :=
  ∃ i, Ready peers x i ∧ y = publish x i

/-- Enrolled neighbours hold the same origins with the same readings. -/
def Consistent (peers : V → List V) : Set (State V L) :=
  {x | ∀ i, ∀ k ∈ peers i, ∀ o,
    (held peers x i o).map Entry.reading = (held peers x k o).map Entry.reading}

/-- The same entries at every owner, including admitting versions and suppliers. -/
def SameJournals (peers : V → List V) (x y : State V L) : Prop :=
  ∀ i, held peers x i = held peers y i

theorem home_protected : ObservationPreserving (Step (L := L) peers) Prod.fst := by
  rintro _ _ ⟨i, _, rfl⟩
  rfl

theorem publish_other (x : State V L) {i j : V} (h : j ≠ i) : (publish x i).2 j = x.2 j := by
  simp [publish, h]

theorem ready_after {x : State V L} {i j : V} (hne : j ≠ i) (hi : Ready peers x i)
    (hj : Ready peers x j) : Ready peers (publish x i) j := by
  refine ⟨by rw [publish_other x hne]; exact hj.1, fun k hk => ?_⟩
  rw [publish_other x hne]
  by_cases h : k = i
  · subst h
    left
    have := (hj.2 k hk).resolve_right hi.1
    simp only [publish, Function.update_self]
    omega
  · rw [publish_other x h]
    exact hj.2 k hk

/-- Two ready owners reach one state in either order. -/
theorem fork {x y z : State V L} (hy : Step peers x y) (hz : Step peers x z) :
    ∃ w, ReflTransGen (Step peers) y w ∧ ReflTransGen (Step peers) z w := by
  obtain ⟨i, hi, rfl⟩ := hy
  obtain ⟨j, hj, rfl⟩ := hz
  by_cases h : j = i
  · subst h
    exact ⟨_, .refl, .refl⟩
  · refine ⟨publish (publish x i) j, .single ⟨j, ready_after h hi hj, rfl⟩,
      .single ⟨i, ready_after (Ne.symm h) hj hi, ?_⟩⟩
    refine Prod.ext rfl ?_
    simp only [publish, Function.update_of_ne h, Function.update_of_ne (Ne.symm h)]
    exact Function.update_comm (Ne.symm h) _ _ _

/-- At the end an owner holds precisely the origins joined to it by enrolled links. -/
theorem holds_component {x : State V L} (h : x ∈ Consistent peers) (i o : V) :
    (held peers x i o).isSome ↔ ReflTransGen (fun a b => b ∈ peers a) i o := by
  constructor
  · rw [held, known_iff]
    generalize x.2 i = r
    intro hr
    induction r generalizing i with
    | zero => exact (show o = i from hr) ▸ .refl
    | succ r ih =>
      rcases hr with hr | ⟨k, hk, hr⟩
      · exact ih i hr
      · exact .head hk (ih k hr)
  · intro hr
    induction hr using ReflTransGen.head_induction_on with
    | refl =>
      rw [held, known_iff]
      exact reach_mono (Nat.zero_le _) (show Reach peers 0 o o from rfl)
    | head hk _ ih =>
      have := congrArg Option.isSome (h _ _ hk o)
      simp only [Option.isSome_map] at this
      rwa [this]

section Finite

variable [Fintype V]

theorem normal_iff_sealed (x : State V L) :
    IsNormalForm (Step peers) x ↔ ∀ i, Sealed peers x.1 (x.2 i) i := by
  constructor
  · intro hn
    by_contra hc
    obtain ⟨j, hj⟩ := not_forall.mp hc
    classical
    obtain ⟨i, hi, hmin⟩ := (Finset.univ.filter fun i => ¬ Sealed peers x.1 (x.2 i) i).exists_min_image
      x.2 ⟨j, by simpa using hj⟩
    refine hn _ ⟨i, ⟨by simpa using hi, fun k _ => ?_⟩, rfl⟩
    by_cases hk : Sealed peers x.1 (x.2 k) k
    · exact .inr hk
    · exact .inl (hmin k (by simpa using hk))
  · rintro h _ ⟨i, hi, _⟩
    exact hi.1 (h i)

/-- The dispatch stops exactly when every pair of enrolled neighbours agrees. -/
theorem complete (symm : ∀ i k, k ∈ peers i → i ∈ peers k) :
    CompleteFor (Step (L := L) peers) (Consistent peers) := by
  intro x
  constructor
  · intro hn i k hk o
    have hs := (normal_iff_sealed x).mp hn
    have share : ∀ a b, b ∈ peers a → Reach peers (x.2 b) b o → Reach peers (x.2 a) a o := by
      intro a b hb h
      have far : Reach peers (max (x.2 a) (x.2 b + 1)) a o :=
        reach_mono (le_max_right _ _) (.inr ⟨b, hb, h⟩)
      rwa [← known_iff (home := x.1), sealed_forever (le_max_left _ _) (hs a), known_iff] at far
    unfold held
    cases hi : table peers x.1 (x.2 i) i o with
    | some e =>
      cases hk' : table peers x.1 (x.2 k) k o with
      | some d => simp [reading_true hi, reading_true hk']
      | none =>
        refine absurd (share k i (symm i k hk) ?_) ((unknown_iff _ _ _).mp hk')
        exact (known_iff (home := x.1) _ _ _).mp (by simp [hi])
    | none =>
      cases hk' : table peers x.1 (x.2 k) k o with
      | none => rfl
      | some d =>
        refine absurd (share i k hk ?_) ((unknown_iff _ _ _).mp hi)
        exact (known_iff (home := x.1) _ _ _).mp (by simp [hk'])
  · rintro hc _ ⟨i, ⟨hp, hr⟩, _⟩
    refine hp ((sealed_iff _ _).mpr fun o ho => ?_)
    rcases ho with ho | ⟨k, hk, ho⟩
    · exact ho
    · have hkk : Reach peers (x.2 k) k o := by
        rcases hr k hk with h | h
        · exact reach_mono h ho
        · rcases le_total (x.2 i) (x.2 k) with h' | h'
          · exact reach_mono h' ho
          · rwa [← known_iff (home := x.1), sealed_forever h' h, known_iff] at ho
      have := congrArg Option.isSome (hc i k hk o)
      simp only [held, Option.isSome_map] at this
      rw [← known_iff (home := x.1)] at hkk ⊢
      rwa [this]

/-- Origins that some owner has yet to receive. -/
def missing (peers : V → List V) (x : State V L) : ℕ :=
  (Finset.univ.filter fun p : V × V => held peers x p.1 p.2 = none).card

theorem descent {x y : State V L} (h : Step peers x y) : missing peers y < missing peers x := by
  obtain ⟨i, hi, rfl⟩ := h
  obtain ⟨o, hnew, hold⟩ : ∃ o, Reach peers (x.2 i + 1) i o ∧ ¬ Reach peers (x.2 i) i o := by
    by_contra hc
    simp only [not_exists, not_and, not_not] at hc
    exact hi.1 ((sealed_iff _ _).mpr hc)
  apply Finset.card_lt_card
  refine (Finset.ssubset_iff_of_subset ?_).mpr ⟨(i, o), ?_, ?_⟩
  · rintro ⟨j, q⟩ hq
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, held] at hq ⊢
    rw [unknown_iff] at hq ⊢
    refine fun hr => hq (reach_mono ?_ hr)
    by_cases hj : j = i
    · subst hj
      simp [publish]
    · rw [publish_other x hj]
  · simpa [held, unknown_iff] using hold
  · simpa [held, publish, unknown_iff] using hnew

theorem terminating : WellFounded fun y x : State V L => Step peers x y :=
  Subrelation.wf (fun {_ _} h => descent h) (measure (missing peers)).wf

theorem normalizes (x : State V L) : WeaklyNormalizing (Step peers) x := by
  induction x using (terminating (peers := peers) (L := L)).induction with
  | _ x ih =>
    by_cases h : ∃ y, Step peers x y
    · obtain ⟨y, hy⟩ := h
      obtain ⟨z, hz, hn⟩ := ih y hy
      exact ⟨z, .head hy hz, hn⟩
    · exact ⟨x, .refl, fun y hy => h ⟨y, hy⟩⟩

/-- Equal home readings give equal final journals, for every two orders of service. -/
theorem consensus : ObserverEndpointUniqueModulo (Step (L := L) peers) Prod.fst
    (SameJournals peers) := by
  intro x y nx ny hxy hx hy hnx hny i
  have hh : nx.1 = ny.1 := (observation_eq_of_reflTransGen home_protected hx).symm.trans
    (hxy.trans (observation_eq_of_reflTransGen home_protected hy))
  have sx := (normal_iff_sealed nx).mp hnx i
  have sy := (normal_iff_sealed ny).mp hny i
  unfold held
  rw [hh] at sx ⊢
  rcases le_total (nx.2 i) (ny.2 i) with h | h
  · exact (sealed_forever h sx).symm
  · exact sealed_forever h sy

/-- The shared home readings determine each consistent set of journals. -/
theorem identifies (symm : ∀ i k, k ∈ peers i → i ∈ peers k) :
    BoundaryIdentifiesModulo (Consistent peers) Prod.fst (SameJournals (L := L) peers) :=
  (boundaryIdentifiesModulo_iff_observerEndpointUniqueModulo home_protected
    (complete symm)).mpr consensus

end Finite

end ReciprocalSeamV5.Journal

/-!
## The paired reports

One pass offers each accepted contact once. Both ends keep the sealed priority, so a
contact is ready when every earlier contact at its two ends is written. The write is any
function of the contact and the two incoming stocks. The fair bits are addressed to the
contact and belong to that function. Every legal order writes the same receipts and
leaves the same stocks.
-/

namespace ReciprocalSeamV5.Pass

open ObservableNormalForms Relation

variable {V K S R : Type*}

/-- Accepted contacts with a priority that is strict wherever two of them share an end. -/
structure Contacts (V K : Type*) where
  one : K → V
  two : K → V
  priority : K → ℕ
  strict : ∀ k l, (one k = one l ∨ one k = two l ∨ two k = one l ∨ two k = two l) →
    priority k = priority l → k = l

namespace Contacts

variable (c : Contacts V K)

def Meet (k l : K) : Prop :=
  c.one k = c.one l ∨ c.one k = c.two l ∨ c.two k = c.one l ∨ c.two k = c.two l

theorem Meet.symm {k l : K} (h : c.Meet k l) : c.Meet l k := by
  rcases h with h | h | h | h
  · exact .inl h.symm
  · exact .inr (.inr (.inl h.symm))
  · exact .inr (.inl h.symm)
  · exact .inr (.inr (.inr h.symm))

end Contacts

/-- The stocks of the owners and the receipts of the written contacts. -/
abbrev State (V K S R : Type*) := (V → S) × (K → Option R)

variable [DecidableEq V] [DecidableEq K] (c : Contacts V K) (w : K → S → S → (S × S) × R)

def Ready (x : State V K S R) (k : K) : Prop :=
  x.2 k = none ∧ ∀ l, c.Meet k l → c.priority l < c.priority k → (x.2 l).isSome

def offer (x : State V K S R) (k : K) : State V K S R :=
  let r := w k (x.1 (c.one k)) (x.1 (c.two k))
  (Function.update (Function.update x.1 (c.one k) r.1.1) (c.two k) r.1.2,
    Function.update x.2 k (some r.2))

def Step (x y : State V K S R) : Prop := ∃ k, Ready c x k ∧ y = offer c w x k

variable {c w}

omit [DecidableEq V] [DecidableEq K] in
/-- Two ready contacts have four different ends. -/
theorem apart {x : State V K S R} {k l : K} (hk : Ready c x k) (hl : Ready c x l)
    (h : k ≠ l) : ¬ c.Meet k l := by
  intro m
  rcases lt_trichotomy (c.priority k) (c.priority l) with hlt | heq | hlt
  · simpa [hk.1] using hl.2 k (Contacts.Meet.symm c m) hlt
  · exact h (c.strict k l m heq)
  · simpa [hl.1] using hk.2 l m hlt

theorem ready_after {x : State V K S R} {k l : K} (h : l ≠ k) (hl : Ready c x l) :
    Ready c (offer c w x k) l := by
  refine ⟨by simpa [offer, h] using hl.1, fun m hm hp => ?_⟩
  by_cases e : m = k
  · simp [offer, e]
  · simpa [offer, e] using hl.2 m hm hp

/-- Disjoint contacts write the same stocks and receipts in either order. -/
theorem commute {x : State V K S R} {k l : K} (hk : Ready c x k) (hl : Ready c x l)
    (h : k ≠ l) : offer c w (offer c w x k) l = offer c w (offer c w x l) k := by
  have far := apart hk hl h
  simp only [Contacts.Meet, not_or] at far
  obtain ⟨h1, h2, h3, h4⟩ := far
  refine Prod.ext (funext fun v => ?_) (funext fun m => ?_)
  · simp only [offer, Function.update_apply]
    split_ifs <;> simp_all
  · simp only [offer, Function.update_apply]
    split_ifs <;> simp_all

theorem fork {x y z : State V K S R} (hy : Step c w x y) (hz : Step c w x z) :
    ∃ u, ReflGen (Step c w) y u ∧ ReflTransGen (Step c w) z u := by
  obtain ⟨k, hk, rfl⟩ := hy
  obtain ⟨l, hl, rfl⟩ := hz
  by_cases h : k = l
  · subst h
    exact ⟨_, .refl, .refl⟩
  · exact ⟨_, .single ⟨l, ready_after (Ne.symm h) hl, rfl⟩,
      .single ⟨k, ready_after h hk, commute hk hl h⟩⟩

/-- All orders that run to the end agree on every stock and every receipt. -/
theorem one_outcome {x y z : State V K S R} (hy : ReflTransGen (Step c w) x y)
    (hz : ReflTransGen (Step c w) x z) (ny : IsNormalForm (Step c w) y)
    (nz : IsNormalForm (Step c w) z) : y = z := by
  obtain ⟨u, hyu, hzu⟩ := church_rosser (fun _ _ _ => fork) hy hz
  have stay : ∀ {a}, IsNormalForm (Step c w) a → ReflTransGen (Step c w) a u → a = u := by
    intro a na h
    rcases h.cases_head with h | ⟨b, hb, _⟩
    · exact h
    · exact absurd hb (na b)
  exact (stay ny hyu).trans (stay nz hzu).symm

section Finite

variable [Fintype K]

/-- The pass stops exactly when every accepted contact is written. -/
theorem written_iff (x : State V K S R) :
    IsNormalForm (Step c w) x ↔ ∀ k, (x.2 k).isSome := by
  constructor
  · intro hn
    by_contra hc
    obtain ⟨j, hj⟩ := not_forall.mp hc
    classical
    obtain ⟨k, hk, hmin⟩ := (Finset.univ.filter fun k => ¬ (x.2 k).isSome).exists_min_image
      c.priority ⟨j, by simpa using hj⟩
    refine hn _ ⟨k, ⟨by simpa using hk, fun l _ hl => ?_⟩, rfl⟩
    by_contra h
    exact absurd (hmin l (by simpa using h)) (not_le.mpr hl)
  · rintro h _ ⟨k, hk, _⟩
    simpa [hk.1] using h k

def unwritten (x : State V K S R) : ℕ := (Finset.univ.filter fun k => x.2 k = none).card

theorem descent {x y : State V K S R} (h : Step c w x y) : unwritten y < unwritten x := by
  obtain ⟨k, hk, rfl⟩ := h
  apply Finset.card_lt_card
  refine (Finset.ssubset_iff_of_subset fun l hl => ?_).mpr ⟨k, by simpa using hk.1, by simp [offer]⟩
  by_cases e : l = k
  · simp [offer, e] at hl
  · simpa [offer, e] using hl

end Finite

end ReciprocalSeamV5.Pass

#print axioms ReciprocalSeamV5.Journal.complete
#print axioms ReciprocalSeamV5.Journal.fork
#print axioms ReciprocalSeamV5.Journal.descent
#print axioms ReciprocalSeamV5.Journal.normalizes
#print axioms ReciprocalSeamV5.Journal.consensus
#print axioms ReciprocalSeamV5.Journal.holds_component
#print axioms ReciprocalSeamV5.Pass.one_outcome
#print axioms ReciprocalSeamV5.Pass.written_iff
#print axioms ReciprocalSeamV5.Pass.descent
