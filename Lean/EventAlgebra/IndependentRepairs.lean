import Mathlib.Logic.Relation
import Mathlib.Data.Set.Basic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Repairs that keep out of each other's way

WHAT IS READ.  Joint states `x : ι → α`: an entry for every patch and seam `i : ι`.  A family of
repairs `a : A` (`Repairs`), each with the set `reads a` of patches and seams it reads and the set
`writes a ⊆ reads a` it writes, a predicate `possible a x` and the state `apply a x` after the repair.
That `a` reads only `reads a` and writes only `writes a` is the content of three fields: whether `a`
is possible and what it writes depend only on the entries in `reads a`, and `a` leaves every entry
outside `writes a` as it is.  A step `x → y` is a possible repair with result `y`.

WHAT IS ASSUMED.  `Independent`: at every state any two different possible repairs `a` and `b`
satisfy `writes a ∩ reads b = ∅` and `writes b ∩ reads a = ∅`.  For the length of runs, a measure
`μ` that every step lowers (the property (R1) of the consensus paper).

WHAT IS PROVED (Proposition "Repairs that keep out of each other's way").
* `commute`: two different possible repairs can be done in either order, with the same result.
* `joinable`: the property (R2): two steps from one state are joined again, by one further step on
  each side or because they end alike.
* `complete_runs_eq` (for every relation with this join property and a measure that every step
  lowers): all complete runs from one state have the same length and the same end.
  `independent_complete_runs_eq` applies it to independent repairs.

A step and a run are units of work.  No statement uses a time of any observer.
-/

namespace OPH.IndependentRepairs

open Relation

variable {X : Type*}

/-! ## Runs of a step relation -/

/-- A run of `n` steps of `r` from `x` to `z`. -/
inductive Run (r : X → X → Prop) : X → ℕ → X → Prop
  | nil (x : X) : Run r x 0 x
  | cons {x y z : X} {n : ℕ} : r x y → Run r y n z → Run r x (n + 1) z

/-- No step of `r` leaves `x`. -/
def Settled (r : X → X → Prop) (x : X) : Prop := ∀ y, ¬ r x y

/-- A run of `r` is a chain of steps of `r`. -/
theorem Run.reflTransGen {r : X → X → Prop} {x z : X} {n : ℕ} (h : Run r x n z) :
    ReflTransGen r x z := by
  induction h with
  | nil x => exact ReflTransGen.refl
  | cons hxy _ ih => exact ReflTransGen.head hxy ih

/-- **Every run can be completed.**  If every step lowers the measure `μ`, a complete run starts at
every state. -/
theorem exists_complete {r : X → X → Prop} (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x) (x : X) :
    ∃ n z, Run r x n z ∧ Settled r z := by
  suffices h : ∀ m, ∀ x, μ x < m → ∃ n z, Run r x n z ∧ Settled r z from
    h _ x (Nat.lt_succ_self _)
  intro m
  induction m with
  | zero => exact fun x hx => absurd hx (Nat.not_lt_zero _)
  | succ m ih =>
    intro x hx
    by_cases hs : ∃ y, r x y
    · obtain ⟨y, hxy⟩ := hs
      obtain ⟨n, z, hr, hz⟩ := ih y (by have := hμ x y hxy; omega)
      exact ⟨n + 1, z, Run.cons hxy hr, hz⟩
    · exact ⟨0, x, Run.nil x, fun y hy => hs ⟨y, hy⟩⟩

/-- **All complete runs from one state have the same length.**  Let every step of `r` lower the
measure `μ`, and let two steps from one state end alike or be joined by one further step on each
side.  Then all complete runs from one state have the same length and end at the same state. -/
theorem complete_runs_eq {r : X → X → Prop} (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x)
    (hd : ∀ x y z, r x y → r x z → y = z ∨ ∃ w, r y w ∧ r z w) {x z z' : X} {n n' : ℕ}
    (h₁ : Run r x n z) (s₁ : Settled r z) (h₂ : Run r x n' z') (s₂ : Settled r z') :
    n = n' ∧ z = z' := by
  suffices h : ∀ m, ∀ x, μ x < m → ∀ n z n' z', Run r x n z → Settled r z → Run r x n' z' →
      Settled r z' → n = n' ∧ z = z' from h _ x (Nat.lt_succ_self _) n z n' z' h₁ s₁ h₂ s₂
  intro m
  induction m with
  | zero => exact fun x hx => absurd hx (Nat.not_lt_zero _)
  | succ m ih =>
    intro x hx n z n' z' h1 s1 h2 s2
    cases h1 with
    | nil =>
      cases h2 with
      | nil => exact ⟨rfl, rfl⟩
      | cons hxy _ => exact absurd hxy (s1 _)
    | cons hxy r1 =>
      cases h2 with
      | nil => exact absurd hxy (s2 _)
      | cons hxy' r2 =>
        rcases hd _ _ _ hxy hxy' with e | ⟨w, hyw, hy'w⟩
        · subst e
          obtain ⟨e1, e2⟩ := ih _ (by have := hμ _ _ hxy; omega) _ _ _ _ r1 s1 r2 s2
          exact ⟨by rw [e1], e2⟩
        · obtain ⟨l, v, hw, sv⟩ := exists_complete μ hμ w
          obtain ⟨e1, e2⟩ :=
            ih _ (by have := hμ _ _ hxy; omega) _ _ _ _ r1 s1 (Run.cons hyw hw) sv
          obtain ⟨e3, e4⟩ :=
            ih _ (by have := hμ _ _ hxy'; omega) _ _ _ _ r2 s2 (Run.cons hy'w hw) sv
          exact ⟨by rw [e1, e3], by rw [e2, e4]⟩

/-! ## Repairs with read and write sets -/

variable {ι α A : Type*}

/-- Repairs on joint states `ι → α` with read and write sets.  The three locality fields say what
"reads" and "writes" mean: whether a repair is possible and what it writes depend only on the
entries it reads, and it leaves every entry it does not write as it is. -/
structure Repairs (ι α A : Type*) where
  /-- The patches and seams that repair `a` reads. -/
  reads : A → Set ι
  /-- The patches and seams that repair `a` writes. -/
  writes : A → Set ι
  /-- A repair reads what it writes. -/
  writes_sub : ∀ a, writes a ⊆ reads a
  /-- Repair `a` is possible at the state `x`. -/
  possible : A → (ι → α) → Prop
  /-- The state after repair `a` at `x`. -/
  apply : A → (ι → α) → (ι → α)
  /-- Whether `a` is possible depends only on the entries it reads. -/
  possible_local : ∀ a x y, (∀ i ∈ reads a, x i = y i) → (possible a x ↔ possible a y)
  /-- Repair `a` leaves every entry outside its write set as it is. -/
  apply_out : ∀ a x i, i ∉ writes a → apply a x i = x i
  /-- What `a` writes depends only on the entries it reads. -/
  apply_local : ∀ a x y, (∀ i ∈ reads a, x i = y i) → ∀ i ∈ writes a, apply a x i = apply a y i

namespace Repairs

variable (S : Repairs ι α A)

/-- A step `x → y`: some repair is possible at `x` and leads to `y`. -/
def Step (x y : ι → α) : Prop := ∃ a, S.possible a x ∧ y = S.apply a x

/-- At every state any two different possible repairs keep out of each other's way: neither writes
what the other reads. -/
def Independent : Prop :=
  ∀ x a b, a ≠ b → S.possible a x → S.possible b x →
    S.writes a ∩ S.reads b = ∅ ∧ S.writes b ∩ S.reads a = ∅

/-- An entry in `s` is not in `t` when the two sets do not meet. -/
theorem not_mem_of_inter_empty {s t : Set ι} (h : s ∩ t = ∅) {i : ι} (hs : i ∈ s) : i ∉ t :=
  fun ht => by
    have hi : i ∈ s ∩ t := ⟨hs, ht⟩
    rw [h] at hi
    exact hi

/-- After `a`, everything that `b` reads is as before, when `a` writes nothing that `b` reads. -/
theorem agree_after {a b : A} (h : S.writes a ∩ S.reads b = ∅) (x : ι → α) :
    ∀ i ∈ S.reads b, S.apply a x i = x i :=
  fun i hi => S.apply_out a x i (fun hw => not_mem_of_inter_empty h hw hi)

/-- **Two different possible repairs can be done in either order, with the same result.** -/
theorem commute (hI : S.Independent) {x : ι → α} {a b : A} (hab : a ≠ b) (ha : S.possible a x)
    (hb : S.possible b x) :
    S.possible b (S.apply a x) ∧ S.possible a (S.apply b x)
      ∧ S.apply b (S.apply a x) = S.apply a (S.apply b x) := by
  obtain ⟨h1, h2⟩ := hI x a b hab ha hb
  have e1 := S.agree_after h1 x
  have e2 := S.agree_after h2 x
  refine ⟨(S.possible_local b _ _ e1).mpr hb, (S.possible_local a _ _ e2).mpr ha, ?_⟩
  funext i
  by_cases hia : i ∈ S.writes a
  · have hib : i ∉ S.writes b :=
      fun hw => not_mem_of_inter_empty h2 hw (S.writes_sub a hia)
    rw [S.apply_out b _ i hib, S.apply_local a _ _ e2 i hia]
  · by_cases hib : i ∈ S.writes b
    · rw [S.apply_out a _ i hia, S.apply_local b _ _ e1 i hib]
    · rw [S.apply_out b _ i hib, S.apply_out a _ i hia, S.apply_out a _ i hia,
        S.apply_out b _ i hib]

/-- **The property (R2) for independent repairs.**  Two steps from one state end alike, or one
further step on each side joins them. -/
theorem joinable (hI : S.Independent) {x y z : ι → α} (hy : S.Step x y) (hz : S.Step x z) :
    y = z ∨ ∃ w, S.Step y w ∧ S.Step z w := by
  obtain ⟨a, ha, rfl⟩ := hy
  obtain ⟨b, hb, rfl⟩ := hz
  by_cases hab : a = b
  · subst hab
    exact Or.inl rfl
  · obtain ⟨p1, p2, e⟩ := S.commute hI hab ha hb
    exact Or.inr ⟨S.apply b (S.apply a x), ⟨b, p1, rfl⟩, ⟨a, p2, e⟩⟩

/-- The property (R2) in the form of the consensus paper: two steps from one state are joined by
runs from both ends. -/
theorem joinable_runs (hI : S.Independent) {x y z : ι → α} (hy : S.Step x y) (hz : S.Step x z) :
    ∃ w, ReflTransGen S.Step y w ∧ ReflTransGen S.Step z w := by
  rcases S.joinable hI hy hz with rfl | ⟨w, hyw, hzw⟩
  · exact ⟨y, ReflTransGen.refl, ReflTransGen.refl⟩
  · exact ⟨w, ReflTransGen.single hyw, ReflTransGen.single hzw⟩

/-- **Repairs that keep out of each other's way.**  For independent repairs and a measure that every
step lowers, all complete runs from one state have the same length and end at the same state. -/
theorem independent_complete_runs_eq (hI : S.Independent) (μ : (ι → α) → ℕ)
    (hμ : ∀ x y, S.Step x y → μ y < μ x) {x z z' : ι → α} {n n' : ℕ}
    (h₁ : Run S.Step x n z) (s₁ : Settled S.Step z) (h₂ : Run S.Step x n' z')
    (s₂ : Settled S.Step z') : n = n' ∧ z = z' :=
  complete_runs_eq μ hμ (fun _ _ _ hy hz => S.joinable hI hy hz) h₁ s₁ h₂ s₂

end Repairs

end OPH.IndependentRepairs

assert_no_sorry OPH.IndependentRepairs.complete_runs_eq
assert_no_sorry OPH.IndependentRepairs.Repairs.commute
assert_no_sorry OPH.IndependentRepairs.Repairs.joinable
assert_no_sorry OPH.IndependentRepairs.Repairs.joinable_runs
assert_no_sorry OPH.IndependentRepairs.Repairs.independent_complete_runs_eq

#print axioms OPH.IndependentRepairs.complete_runs_eq
#print axioms OPH.IndependentRepairs.Repairs.commute
#print axioms OPH.IndependentRepairs.Repairs.joinable
#print axioms OPH.IndependentRepairs.Repairs.joinable_runs
#print axioms OPH.IndependentRepairs.Repairs.independent_complete_runs_eq
