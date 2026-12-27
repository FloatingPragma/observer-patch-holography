import Mathlib.Logic.Relation
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Finset.Max
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# The repair law: the shared order of named observers

WHAT IS READ.  A set `E` of records and a set `O` of observers.  For each observer `o` the
records of its book at its cut (`holds o`) and the dependencies that its book records
(`dep o a b`: the book records that `b` rests on `a`, for example an entry on the entry before it,
a credit on the debit of the same contact, a page on the pages it names).  Copies of one original
are one element of `E`.  What a holder adds to its copy (the version of arrival, the route and the
supplier, its clock reading at arrival, its chart) is no part of a record of `E`.  For a set `U`
of observers, `Recorded dep U` is the union of the dependencies recorded in the books of `U`, and
`Precedes dep U` is its transitive closure: `a` precedes `b` for `U` when a chain of recorded
dependencies leads from `a` to `b`.

WHAT IS ASSUMED.  Each statement names its hypotheses.  No statement uses a duration, a distance,
a dimension or a chart.

WHAT IS PROVED.

* `order_exists_iff_acyclic`, `least_order`: a strict order that contains a relation exists
  exactly when the relation has no cycle, and then the chains of the relation are the least such
  order.  So the consensus causal set of `U`, the records with the least order that contains the
  dependencies recorded in the books of `U`, exists when these dependencies have no cycle.
* `consensus_causal_set` (the shared order is a quotient, part (a)): for `U ⊆ W` and acyclic
  dependencies of `W`, the dependencies of `U` have no cycle, the orders of `U` and `W` are the
  least strict orders that contain their dependencies, and the order of `U` lies in the order of
  `W`.  `more_observers_order_more`: in an example with two observers, both together order two
  records of Ada's book that Ada's book leaves unordered.
* `same_past` (part (b)): let every dependency recorded in a book of `W` be one that its original
  names, and let a book of `U` that holds an original hold every original it rests on and record
  those dependencies.  Then a record precedes a record of a book of `U` in the order of `W`
  exactly when it precedes it in the order of `U`.
* `causal_order` (one causal order, the part that holds for every relation): if a writing index
  rises along every arrow, no chain of arrows returns to its start, the chains form a strict order
  that is the least transitive relation containing the arrows, and the writing index rises along
  every chain.  The hypothesis is the step "the order of writing contains every arrow".
* `any_clock_fits`, `any_clock_fits_records` (any clock fits): on finitely many records with a
  strict order, every strictly increasing assignment of real times to a chain extends to a time
  on all records that rises along the order.

A writing index is a work index of the computation.  It is no time of any observer.  The times of
`any_clock_fits` are any calibration a reader chooses, and each of them fits the order.
-/

namespace OPH.PayRule.SharedOrder

open Relation

/-! ## Chains, writing indices and the least order -/

section Order

variable {E : Type*}

/-- **A writing index rises along chains.**  If a writing index `w` rises along every arrow of
`R`, it rises along every chain of arrows. -/
theorem index_lt_of_chain {α : Type*} [Preorder α] {R : E → E → Prop} (w : E → α)
    (hw : ∀ a b, R a b → w a < w b) {a b : E} (h : TransGen R a b) : w a < w b := by
  induction h with
  | single hab => exact hw _ _ hab
  | tail _ hbc ih => exact lt_trans ih (hw _ _ hbc)

/-- **No chain returns.**  If a writing index rises along every arrow of `R`, no chain of arrows
returns to its start. -/
theorem acyclic_of_index {α : Type*} [Preorder α] {R : E → E → Prop} (w : E → α)
    (hw : ∀ a b, R a b → w a < w b) (e : E) : ¬ TransGen R e e :=
  fun h => lt_irrefl _ (index_lt_of_chain w hw h)

/-- **The least order.**  Every transitive relation that contains the arrows of `R` contains every
chain of arrows.  This is `EventAlgebra.ObserverProtocol.shared_order_least`, stated here with
narrow imports. -/
theorem chains_least {R : E → E → Prop} (T : E → E → Prop)
    (hT : ∀ {a b d : E}, T a b → T b d → T a d) (hR : ∀ a b, R a b → T a b) {a b : E}
    (h : TransGen R a b) : T a b := by
  induction h with
  | single hab => exact hR _ _ hab
  | tail _ hbc ih => exact hT ih (hR _ _ hbc)

/-- **An order exists exactly without a cycle.**  A strict order that contains the arrows of `R`
exists exactly when no chain of arrows returns to its start.  The chains of arrows are then such
an order, and by `chains_least` the least one. -/
theorem order_exists_iff_acyclic (R : E → E → Prop) :
    (∃ T : E → E → Prop, (∀ e, ¬ T e e) ∧ (∀ {a b d : E}, T a b → T b d → T a d)
        ∧ ∀ a b, R a b → T a b)
      ↔ ∀ e, ¬ TransGen R e e := by
  constructor
  · rintro ⟨T, hirr, htr, hR⟩ e he
    exact hirr e (chains_least T htr hR he)
  · intro hacyc
    exact ⟨TransGen R, hacyc, fun hab hbd => hab.trans hbd, fun _ _ h => TransGen.single h⟩

/-- **One causal order, the part that holds for every relation.**  Let a writing index rise along
every arrow of `R`.  Then no chain of arrows returns to its start, the chains of arrows are
transitive, they lie in every transitive relation that contains the arrows, and the writing index
rises along every chain. -/
theorem causal_order {α : Type*} [Preorder α] (R : E → E → Prop) (w : E → α)
    (hw : ∀ a b, R a b → w a < w b) :
    (∀ e, ¬ TransGen R e e)
      ∧ (∀ {a b d : E}, TransGen R a b → TransGen R b d → TransGen R a d)
      ∧ (∀ T : E → E → Prop, (∀ {a b d : E}, T a b → T b d → T a d) →
          (∀ a b, R a b → T a b) → ∀ a b, TransGen R a b → T a b)
      ∧ (∀ a b, TransGen R a b → w a < w b) :=
  ⟨acyclic_of_index w hw, fun hab hbd => hab.trans hbd,
    fun T hT hR _ _ h => chains_least T hT hR h, fun _ _ h => index_lt_of_chain w hw h⟩

end Order

/-! ## The shared order of a set of observers -/

section Quotient

variable {O E : Type*}

/-- The dependencies recorded in the books of the observers in `U`: `Recorded dep U a b` holds
when the book of some observer of `U` records that `b` rests on `a`. -/
def Recorded (dep : O → E → E → Prop) (U : Set O) (a b : E) : Prop := ∃ o ∈ U, dep o a b

/-- The order of the observers in `U`: `a` precedes `b` when a chain of dependencies recorded in
the books of `U` leads from `a` to `b`. -/
def Precedes (dep : O → E → E → Prop) (U : Set O) : E → E → Prop := TransGen (Recorded dep U)

variable {dep : O → E → E → Prop} {U W : Set O}

/-- A dependency recorded in a book of `U` is recorded in a book of every larger set of
observers. -/
theorem recorded_mono (hUW : U ⊆ W) {a b : E} (h : Recorded dep U a b) : Recorded dep W a b := by
  obtain ⟨o, ho, hd⟩ := h
  exact ⟨o, hUW ho, hd⟩

/-- **More observers order no less.**  The order of `U` lies in the order of every larger set
`W`. -/
theorem precedes_mono (hUW : U ⊆ W) {a b : E} (h : Precedes dep U a b) : Precedes dep W a b :=
  TransGen.mono (fun _ _ => recorded_mono hUW) h

/-- **The consensus causal set exists.**  If the dependencies recorded in the books of `U` have no
cycle, the order of `U` is irreflexive and transitive, and it lies in every transitive relation
that contains these dependencies. -/
theorem least_order (hacyc : ∀ e, ¬ Precedes dep U e e) :
    (∀ e, ¬ Precedes dep U e e)
      ∧ (∀ {a b d : E}, Precedes dep U a b → Precedes dep U b d → Precedes dep U a d)
      ∧ ∀ T : E → E → Prop, (∀ {a b d : E}, T a b → T b d → T a d) →
          (∀ a b, Recorded dep U a b → T a b) → ∀ a b, Precedes dep U a b → T a b :=
  ⟨hacyc, fun hab hbd => TransGen.trans hab hbd, fun T hT hR _ _ h => chains_least T hT hR h⟩

/-- **The shared order is a quotient, part (a).**  Let `U ⊆ W` and let the dependencies recorded in
the books of `W` have no cycle.  Then the dependencies of `U` have no cycle, the orders of `U` and
of `W` are transitive and each lies in every transitive relation that contains its dependencies,
and the order of `U` lies in the order of `W`. -/
theorem consensus_causal_set (hUW : U ⊆ W) (hacyc : ∀ e, ¬ Precedes dep W e e) :
    (∀ e, ¬ Precedes dep U e e)
      ∧ (∀ {a b d : E}, Precedes dep U a b → Precedes dep U b d → Precedes dep U a d)
      ∧ (∀ T : E → E → Prop, (∀ {a b d : E}, T a b → T b d → T a d) →
          (∀ a b, Recorded dep U a b → T a b) → ∀ a b, Precedes dep U a b → T a b)
      ∧ (∀ {a b d : E}, Precedes dep W a b → Precedes dep W b d → Precedes dep W a d)
      ∧ (∀ T : E → E → Prop, (∀ {a b d : E}, T a b → T b d → T a d) →
          (∀ a b, Recorded dep W a b → T a b) → ∀ a b, Precedes dep W a b → T a b)
      ∧ ∀ a b, Precedes dep U a b → Precedes dep W a b := by
  have hU : ∀ e, ¬ Precedes dep U e e := fun e h => hacyc e (precedes_mono hUW h)
  obtain ⟨-, hUt, hUl⟩ := least_order hU
  obtain ⟨-, hWt, hWl⟩ := least_order hacyc
  exact ⟨hU, hUt, hUl, hWt, hWl, fun _ _ h => precedes_mono hUW h⟩

/-- The records of a book of `U` that precede a record `r` for `W` precede it for `U`, when the
dependencies are the ones the originals name and the books of `U` are closed under them.  The
proof follows a chain of `W` from its last step back. -/
theorem precedes_of_held {holds : O → E → Prop} {base : E → E → Prop}
    (hbase : ∀ o ∈ W, ∀ a b, dep o a b → base a b)
    (hclosed : ∀ o ∈ U, ∀ a b, holds o b → base a b → holds o a ∧ dep o a b)
    {a r : E} (h : Precedes dep W a r) : ∀ o ∈ U, holds o r → Precedes dep U a r := by
  unfold Precedes at h ⊢
  induction h with
  | single hab =>
    intro o ho hr
    obtain ⟨o', ho', hd⟩ := hab
    exact TransGen.single ⟨o, ho, (hclosed o ho _ _ hr (hbase o' ho' _ _ hd)).2⟩
  | tail _ hbc ih =>
    intro o ho hr
    obtain ⟨o', ho', hd⟩ := hbc
    obtain ⟨hb, hdo⟩ := hclosed o ho _ _ hr (hbase o' ho' _ _ hd)
    exact TransGen.tail (ih o ho hb) ⟨o, ho, hdo⟩

/-- **The shared order is a quotient, part (b).**  Let `U ⊆ W`.  Let every dependency recorded in a
book of `W` be one that its original names (`base a b`: the original `b` names `a` as a record it
rests on), and let a book of `U` that holds an original hold every original it rests on and record
that dependency.  Then for a record `r` of a book of `U`, a record precedes `r` in the order of `W`
exactly when it precedes `r` in the order of `U`. -/
theorem same_past {holds : O → E → Prop} {base : E → E → Prop} (hUW : U ⊆ W)
    (hbase : ∀ o ∈ W, ∀ a b, dep o a b → base a b)
    (hclosed : ∀ o ∈ U, ∀ a b, holds o b → base a b → holds o a ∧ dep o a b)
    {o : O} (ho : o ∈ U) {r : E} (hr : holds o r) (a : E) :
    Precedes dep W a r ↔ Precedes dep U a r :=
  ⟨fun h => precedes_of_held hbase hclosed h o ho hr, precedes_mono hUW⟩

end Quotient

/-! ## An example: a pair that only more observers order -/

/-- The two observers of the example. -/
inductive Watcher
  | ada
  | bea
  deriving DecidableEq

/-- The three records of the example. -/
inductive Entry
  | x
  | y
  | z
  deriving DecidableEq

/-- The books of the example: Bea's book records that `y` rests on `x` and that `z` rests on `y`,
and Ada's book records no dependency. -/
def exampleDep : Watcher → Entry → Entry → Prop
  | .bea, .x, .y => True
  | .bea, .y, .z => True
  | _, _, _ => False

/-- The records of the example: Ada's book holds `x` and `z`, and Bea's book holds all three. -/
def exampleHolds : Watcher → Entry → Prop
  | .ada, .y => False
  | _, _ => True

/-- A writing index of the example. -/
def exampleIndex : Entry → ℕ
  | .x => 0
  | .y => 1
  | .z => 2

/-- **More observers can order more.**  In the example the dependencies of the two observers have
no cycle, Ada's book holds `x` and `z`, the two observers together order `x` before `z`, and Ada
alone orders the two in neither direction. -/
theorem more_observers_order_more :
    (∀ e, ¬ Precedes exampleDep Set.univ e e)
      ∧ exampleHolds .ada .x ∧ exampleHolds .ada .z
      ∧ Precedes exampleDep Set.univ .x .z
      ∧ ¬ Precedes exampleDep {Watcher.ada} .x .z
      ∧ ¬ Precedes exampleDep {Watcher.ada} .z .x := by
  have hidx : ∀ a b, Recorded exampleDep Set.univ a b → exampleIndex a < exampleIndex b := by
    rintro a b ⟨o, -, h⟩
    cases o <;> cases a <;> cases b <;> simp [exampleDep, exampleIndex] at h ⊢
  have hada : ∀ a b, ¬ Recorded exampleDep {Watcher.ada} a b := by
    rintro a b ⟨o, ho, h⟩
    rw [Set.mem_singleton_iff] at ho
    subst ho
    cases a <;> cases b <;> simp [exampleDep] at h
  have hnone : ∀ a b, ¬ Precedes exampleDep {Watcher.ada} a b := by
    intro a b h
    unfold Precedes at h
    cases h with
    | single h => exact hada _ _ h
    | tail _ h => exact hada _ _ h
  have hxy : Recorded exampleDep Set.univ .x .y := ⟨.bea, Set.mem_univ _, trivial⟩
  have hyz : Recorded exampleDep Set.univ .y .z := ⟨.bea, Set.mem_univ _, trivial⟩
  exact ⟨acyclic_of_index exampleIndex hidx, trivial, trivial,
    TransGen.tail (TransGen.single hxy) hyz, hnone _ _, hnone _ _⟩

/-! ## Any clock fits -/

/-- Strictly increasing real times on the places of a chain have a positive least gap: some
`δ` with `0 < δ ≤ 1` is at most `τ k - τ j` for all places `j < k`. -/
theorem exists_gap {n : ℕ} {τ : Fin (n + 1) → ℝ} (hτ : StrictMono τ) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1 ∧ ∀ j k, j < k → δ ≤ τ k - τ j := by
  classical
  obtain ⟨D, hD⟩ : ∃ D : Finset ℝ, D = insert 1
      ((Finset.univ.filter (fun p : Fin (n + 1) × Fin (n + 1) => p.1 < p.2)).image
        (fun p => τ p.2 - τ p.1)) := ⟨_, rfl⟩
  have hne : D.Nonempty := by
    rw [hD]
    exact Finset.insert_nonempty _ _
  have h1 : (1 : ℝ) ∈ D := by
    rw [hD]
    exact Finset.mem_insert_self _ _
  have hgap : ∀ j k : Fin (n + 1), j < k → τ k - τ j ∈ D := by
    intro j k hjk
    rw [hD]
    exact Finset.mem_insert_of_mem (Finset.mem_image.mpr
      ⟨(j, k), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hjk⟩, rfl⟩)
  have hpos : ∀ x ∈ D, 0 < x := by
    intro x hx
    rw [hD] at hx
    rcases Finset.mem_insert.mp hx with h | h
    · rw [h]
      exact one_pos
    · obtain ⟨p, hp, hpe⟩ := Finset.mem_image.mp h
      rw [← hpe]
      exact sub_pos.mpr (hτ (Finset.mem_filter.mp hp).2)
  exact ⟨D.min' hne, hpos _ (Finset.min'_mem D hne), Finset.min'_le D 1 h1,
    fun j k hjk => Finset.min'_le D _ (hgap j k hjk)⟩

section AnyClock

variable {E : Type*} (lt : E → E → Prop) {n : ℕ} (c : Fin (n + 1) → E) (τ : Fin (n + 1) → ℝ)

open scoped Classical in
/-- The places of the chain `c` at or before the record `a`. -/
noncomputable def chainBelow (a : E) : Finset (Fin (n + 1)) :=
  Finset.univ.filter (fun k => lt (c k) a ∨ c k = a)

/-- The time of the last place of the chain at or before `a`, and `τ 0 - 1` when no place of the
chain lies at or before `a`. -/
noncomputable def floorTime (a : E) : ℝ :=
  if h : (chainBelow lt c a).Nonempty then τ ((chainBelow lt c a).max' h) else τ 0 - 1

open scoped Classical in
/-- The number of records strictly before `a`. -/
noncomputable def depth [Fintype E] (a : E) : ℕ := (Finset.univ.filter (fun x => lt x a)).card

open scoped Classical in
/-- The fitted time: a place of the chain gets its own time, and a record off the chain gets the
time of the last place of the chain before it, raised by `ε * (1 + depth lt a)`. -/
noncomputable def fittedTime [Fintype E] (ε : ℝ) (a : E) : ℝ :=
  if ∃ k, c k = a then floorTime lt c τ a else floorTime lt c τ a + ε * (1 + depth lt a)

variable {lt c τ}

/-- On a strict chain of a strict order the order of two places is the order of their
indices. -/
theorem chain_lt_iff (irrefl : ∀ a, ¬ lt a a) (trans : ∀ a b d, lt a b → lt b d → lt a d)
    (hc : ∀ i j, i < j → lt (c i) (c j)) {i j : Fin (n + 1)} : lt (c i) (c j) ↔ i < j := by
  refine ⟨fun h => ?_, hc i j⟩
  by_contra hij
  rcases (not_lt.mp hij).lt_or_eq with hji | hji
  · exact irrefl _ (trans _ _ _ h (hc j i hji))
  · rw [hji] at h
    exact irrefl _ h

/-- The places of a strict chain are distinct records. -/
theorem chain_eq_iff (irrefl : ∀ a, ¬ lt a a) (hc : ∀ i j, i < j → lt (c i) (c j))
    {i j : Fin (n + 1)} : c i = c j ↔ i = j := by
  refine ⟨fun h => ?_, congrArg c⟩
  by_contra hij
  rcases lt_or_gt_of_ne hij with hl | hl
  · have h' := hc i j hl
    rw [h] at h'
    exact irrefl _ h'
  · have h' := hc j i hl
    rw [h] at h'
    exact irrefl _ h'

/-- The places of the chain at or before its place `j` are the places up to `j`. -/
theorem mem_chainBelow_chain (irrefl : ∀ a, ¬ lt a a) (trans : ∀ a b d, lt a b → lt b d → lt a d)
    (hc : ∀ i j, i < j → lt (c i) (c j)) (j k : Fin (n + 1)) :
    k ∈ chainBelow lt c (c j) ↔ k ≤ j := by
  simp only [chainBelow, Finset.mem_filter, Finset.mem_univ, true_and]
  rw [chain_lt_iff irrefl trans hc, chain_eq_iff irrefl hc]
  exact le_iff_lt_or_eq.symm

/-- The floor time of a place of the chain is its own time. -/
theorem floorTime_chain (irrefl : ∀ a, ¬ lt a a) (trans : ∀ a b d, lt a b → lt b d → lt a d)
    (hc : ∀ i j, i < j → lt (c i) (c j)) (j : Fin (n + 1)) : floorTime lt c τ (c j) = τ j := by
  have hj : j ∈ chainBelow lt c (c j) := (mem_chainBelow_chain irrefl trans hc j j).mpr le_rfl
  have hne : (chainBelow lt c (c j)).Nonempty := ⟨j, hj⟩
  rw [floorTime, dif_pos hne]
  congr 1
  exact le_antisymm
    (Finset.max'_le _ _ _ fun k hk => (mem_chainBelow_chain irrefl trans hc j k).mp hk)
    (Finset.le_max' _ _ hj)

/-- When the places of the chain at or before `a` are among those at or before `b`, the floor
times of `a` and `b` are equal, or the floor time of `b` exceeds that of `a` by at least `δ`, for
every `δ ≤ 1` that is at most every gap of the times. -/
theorem floorTime_step (hτ : StrictMono τ) {δ : ℝ} (hδ1 : δ ≤ 1)
    (hδ : ∀ j k, j < k → δ ≤ τ k - τ j) {a b : E}
    (hsub : chainBelow lt c a ⊆ chainBelow lt c b) :
    floorTime lt c τ a = floorTime lt c τ b ∨ floorTime lt c τ a + δ ≤ floorTime lt c τ b := by
  unfold floorTime
  by_cases ha : (chainBelow lt c a).Nonempty
  · have hb : (chainBelow lt c b).Nonempty := ha.mono hsub
    rw [dif_pos ha, dif_pos hb]
    have hle : (chainBelow lt c a).max' ha ≤ (chainBelow lt c b).max' hb :=
      Finset.max'_subset ha hsub
    rcases hle.lt_or_eq with hlt | heq
    · right
      have := hδ _ _ hlt
      linarith
    · left
      rw [heq]
  · rw [dif_neg ha]
    by_cases hb : (chainBelow lt c b).Nonempty
    · right
      rw [dif_pos hb]
      have : τ 0 ≤ τ ((chainBelow lt c b).max' hb) := hτ.monotone (Fin.zero_le _)
      linarith
    · left
      rw [dif_neg hb]

/-- **Any clock fits.**  Let `lt` be a strict order on finitely many records, let `c 0, …, c n` be
a strict chain of it (the records of one observer), and let `τ 0 < … < τ n` be any real numbers.
Then some `T : E → ℝ` takes the value `τ k` at `c k` and rises along the order: `T a < T b`
whenever `lt a b`. -/
theorem any_clock_fits [Fintype E] (irrefl : ∀ a, ¬ lt a a)
    (trans : ∀ a b d, lt a b → lt b d → lt a d) (hc : ∀ i j, i < j → lt (c i) (c j))
    (hτ : StrictMono τ) : ∃ T : E → ℝ, (∀ k, T (c k) = τ k) ∧ ∀ a b, lt a b → T a < T b := by
  obtain ⟨δ, hδ0, hδ1, hδ⟩ := exists_gap hτ
  have hpos : (0 : ℝ) < (Fintype.card E : ℝ) + 2 := by positivity
  set ε : ℝ := δ / ((Fintype.card E : ℝ) + 2)
  have hε0 : 0 < ε := div_pos hδ0 hpos
  have hεmul : ε * ((Fintype.card E : ℝ) + 2) = δ := div_mul_cancel₀ δ hpos.ne'
  have hεδ : ∀ a, ε * (1 + (depth lt a : ℝ)) < δ := by
    intro a
    have hd : (depth lt a : ℝ) ≤ Fintype.card E := by
      unfold depth
      exact_mod_cast Finset.card_le_univ _
    calc ε * (1 + (depth lt a : ℝ)) < ε * ((Fintype.card E : ℝ) + 2) :=
          mul_lt_mul_of_pos_left (by linarith) hε0
      _ = δ := hεmul
  have hεpos : ∀ a, 0 < ε * (1 + (depth lt a : ℝ)) := fun a => mul_pos hε0 (by positivity)
  refine ⟨fittedTime lt c τ ε, fun k => ?_, fun a b hab => ?_⟩
  · rw [fittedTime, if_pos (show ∃ j, c j = c k from ⟨k, rfl⟩), floorTime_chain irrefl trans hc]
  · have hsub : chainBelow lt c a ⊆ chainBelow lt c b := by
      intro k hk
      simp only [chainBelow, Finset.mem_filter, Finset.mem_univ, true_and] at hk ⊢
      rcases hk with h | h
      · exact Or.inl (trans _ _ _ h hab)
      · exact Or.inl (h ▸ hab)
    have hdepth : depth lt a < depth lt b := by
      unfold depth
      apply Finset.card_lt_card
      rw [Finset.ssubset_iff_of_subset]
      · exact ⟨a, by simpa using hab, by simpa using irrefl a⟩
      · intro x hx
        simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx ⊢
        exact trans _ _ _ hx hab
    have hTa : fittedTime lt c τ ε a ≤ floorTime lt c τ a + ε * (1 + (depth lt a : ℝ)) := by
      unfold fittedTime
      split_ifs
      · linarith [hεpos a]
      · exact le_rfl
    have hTb : floorTime lt c τ b ≤ fittedTime lt c τ ε b := by
      unfold fittedTime
      split_ifs
      · exact le_rfl
      · linarith [hεpos b]
    rcases floorTime_step hτ hδ1 hδ hsub with heq | hgap
    · by_cases hb : ∃ j, c j = b
      · exfalso
        obtain ⟨j, rfl⟩ := hb
        rw [floorTime_chain irrefl trans hc] at heq
        unfold floorTime at heq
        split_ifs at heq with ha
        · have hk := hτ.injective heq
          have hmem := Finset.max'_mem (chainBelow lt c a) ha
          rw [hk] at hmem
          simp only [chainBelow, Finset.mem_filter, Finset.mem_univ, true_and] at hmem
          rcases hmem with h | h
          · exact irrefl _ (trans _ _ _ hab h)
          · rw [h] at hab
            exact irrefl _ hab
        · have : τ 0 ≤ τ j := hτ.monotone (Fin.zero_le _)
          linarith
      · have hd : (depth lt a : ℝ) < depth lt b := by exact_mod_cast hdepth
        have hTb' : fittedTime lt c τ ε b = floorTime lt c τ b + ε * (1 + (depth lt b : ℝ)) := by
          rw [fittedTime, if_neg hb]
        rw [hTb']
        unfold fittedTime
        split_ifs
        · linarith [hεpos b]
        · have : ε * (1 + (depth lt a : ℝ)) < ε * (1 + (depth lt b : ℝ)) :=
            mul_lt_mul_of_pos_left (by linarith) hε0
          linarith
    · linarith [hεδ a]

end AnyClock

/-- **Any clock fits, for records.**  On finitely many records whose dependencies `R` have no
cycle, every strictly increasing assignment of real times to a chain of the order extends to a
time on all records that rises along every chain of dependencies. -/
theorem any_clock_fits_records {E : Type*} [Fintype E] (R : E → E → Prop)
    (hacyc : ∀ e, ¬ TransGen R e e) {n : ℕ} (c : Fin (n + 1) → E)
    (hc : ∀ i j, i < j → TransGen R (c i) (c j)) (τ : Fin (n + 1) → ℝ) (hτ : StrictMono τ) :
    ∃ T : E → ℝ, (∀ k, T (c k) = τ k) ∧ ∀ a b, TransGen R a b → T a < T b :=
  any_clock_fits hacyc (fun _ _ _ hab hbd => hab.trans hbd) hc hτ

end OPH.PayRule.SharedOrder

#print axioms OPH.PayRule.SharedOrder.order_exists_iff_acyclic
#print axioms OPH.PayRule.SharedOrder.causal_order
#print axioms OPH.PayRule.SharedOrder.consensus_causal_set
#print axioms OPH.PayRule.SharedOrder.same_past
#print axioms OPH.PayRule.SharedOrder.more_observers_order_more
#print axioms OPH.PayRule.SharedOrder.any_clock_fits
#print axioms OPH.PayRule.SharedOrder.any_clock_fits_records
