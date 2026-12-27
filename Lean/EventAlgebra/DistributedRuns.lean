import ObserverPatchHolography.AbstractRewriting
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Distributed runs compute the one outcome; settling commutes with coarse reading

WHAT IS READ.  A set `X` of joint states of the observers with a repair relation `r` (`r x y`:
some repair leads from `x` to `y`); a set `D` of states of the machines that compute the screen,
the map `P : D → X` that sends a state of the machines to the joint state of the observers it
represents, and a run `d : ℕ → D` of the machines.  For the coarse reading, a second set `Y` of
coarse states with its own repair relation and a map `ρ : X → Y`.

WHAT IS ASSUMED.  (R1): a measure `μ : X → ℕ` that every repair lowers.  (R2): two repairs from one
state can be joined by further repairs (`OPH.AbstractRewriting.LocallyConfluent`).  A step
`t → t + 1` of the machines is admissible (`Admissible`) when it is a commit,
`P (d t) →* P (d (t + 1))` by repairs, a stutter, `P (d (t + 1)) = P (d t)`, or a rollback,
`P (d (t + 1)) = P (d k)` for an earlier `k ≤ t` of the same run.  A repair morphism
(`RepairMorphism`) sends every fine repair to a run of coarse repairs, possibly empty, and settled
fine states to settled coarse states.

WHAT IS PROVED (consensus paper, Section "The same books, however they are computed").
* `terminating_of_measure`, `exists_settled`: under (R1) every run stops and every state reaches a
  settled state.  `outcome` picks one; under (R1) and (R2) it is the only one (`outcome_unique`),
  and `x →* y` gives `N(y) = N(x)` (`outcome_of_reaches`), as in Theorem `thm:confluence`.
* `reaches_of_admissible`, `distributed`, `distributed_reading`, `two_runs_agree`: Theorem
  `thm:distributed`.  Every state of an admissible run is reached from the start by repairs and has
  the outcome of the start; a settled end is that outcome; every reading of a settled end has its
  value on the outcome; two admissible runs from one start, with any machines and any projection,
  end at the same settled state.
* `runs_map`, `coarse_of_settled`, `coarse`: Theorem `thm:coarse`, `ρ ∘ N_s = N_r ∘ ρ`.  The fine
  side needs only (R1) here, so that its outcome exists; (R2) is used on the coarse side.
-/

namespace OPH.DistributedRuns

open Relation OPH.AbstractRewriting

section Outcome

variable {X : Type*} (r : X → X → Prop) (μ : X → ℕ)

/-- **(R1) stops every run.**  If every repair lowers a measure with values in `ℕ`, there is no
infinite run of repairs. -/
theorem terminating_of_measure (hμ : ∀ x y, r x y → μ y < μ x) : Terminating r := by
  have hwf : WellFounded (InvImage (· < ·) μ) := InvImage.wf μ wellFounded_lt
  exact Subrelation.wf (fun {a b} h => hμ b a h) hwf

/-- **(R1) gives a settled end.**  If every repair lowers a measure with values in `ℕ`, every state
reaches a settled state by repairs. -/
theorem exists_settled (hμ : ∀ x y, r x y → μ y < μ x) (x : X) : ∃ y, ReducesToNF r x y := by
  refine (InvImage.wf μ wellFounded_lt).induction (C := fun x => ∃ y, ReducesToNF r x y) x ?_
  intro x ih
  by_cases hx : IsNormalForm r x
  · exact ⟨x, ReflTransGen.refl, hx⟩
  · simp only [IsNormalForm, not_forall, not_not] at hx
    obtain ⟨y, hy⟩ := hx
    obtain ⟨z, hz, hnf⟩ := ih y (hμ x y hy)
    exact ⟨z, ReflTransGen.head hy hz, hnf⟩

/-- **The outcome `N(x)`.**  Under (R1), a settled state that repairs reach from `x`. -/
noncomputable def outcome (hμ : ∀ x y, r x y → μ y < μ x) (x : X) : X :=
  Classical.choose (exists_settled r μ hμ x)

/-- The outcome is reached from `x` by repairs and is settled. -/
theorem outcome_spec (hμ : ∀ x y, r x y → μ y < μ x) (x : X) :
    ReducesToNF r x (outcome r μ hμ x) :=
  Classical.choose_spec (exists_settled r μ hμ x)

/-- **One outcome.**  Under (R1) and (R2), every settled state that repairs reach from `x` is the
outcome `N(x)`. -/
theorem outcome_unique (hμ : ∀ x y, r x y → μ y < μ x) (hlc : LocallyConfluent r) {x y : X}
    (hy : ReducesToNF r x y) : y = outcome r μ hμ x :=
  newman_unique_nf r (terminating_of_measure r μ hμ) hlc hy (outcome_spec r μ hμ x)

/-- **Repairs keep the outcome.**  Under (R1) and (R2), if repairs lead from `x` to `y`, then
`N(y) = N(x)`. -/
theorem outcome_of_reaches (hμ : ∀ x y, r x y → μ y < μ x) (hlc : LocallyConfluent r)
    {x y : X} (h : ReflTransGen r x y) : outcome r μ hμ y = outcome r μ hμ x := by
  have hy := outcome_spec r μ hμ y
  exact outcome_unique r μ hμ hlc ⟨h.trans hy.1, hy.2⟩

end Outcome

section Runs

variable {X : Type*} (r : X → X → Prop) {D : Type*}

/-- **An admissible step** `t → t + 1` of a run `d` of the machines, read through `P`: a commit
(repairs lead from `P (d t)` to `P (d (t + 1))`), a stutter (the joint state of the observers is
unchanged) or a rollback (the joint state returns to that of an earlier step `k ≤ t` of the same
run). -/
def Admissible (P : D → X) (d : ℕ → D) (t : ℕ) : Prop :=
  ReflTransGen r (P (d t)) (P (d (t + 1))) ∨ P (d (t + 1)) = P (d t) ∨
    ∃ k ≤ t, P (d (t + 1)) = P (d k)

/-- **Admissible runs stay on repair runs.**  If the steps `0 → 1 → ⋯ → m` of the machines are
admissible, every joint state `P (d t)`, `t ≤ m`, is reached from `P (d 0)` by repairs. -/
theorem reaches_of_admissible (P : D → X) (d : ℕ → D) (m : ℕ)
    (hadm : ∀ t < m, Admissible r P d t) :
    ∀ t ≤ m, ReflTransGen r (P (d 0)) (P (d t)) := by
  have key : ∀ t, t ≤ m → ∀ k ≤ t, ReflTransGen r (P (d 0)) (P (d k)) := by
    intro t
    induction t with
    | zero =>
      intro _ k hk
      rw [Nat.le_zero.mp hk]
    | succ t ih =>
      intro ht k hk
      rcases Nat.lt_or_ge k (t + 1) with hlt | hge
      · exact ih (by omega) k (by omega)
      · have hk' : k = t + 1 := by omega
        subst hk'
        rcases hadm t (by omega) with hc | hs | ⟨j, hj, hr⟩
        · exact (ih (by omega) t le_rfl).trans hc
        · rw [hs]
          exact ih (by omega) t le_rfl
        · rw [hr]
          exact ih (by omega) j hj
  exact fun t ht => key t ht t le_rfl

/-- **Distributed runs compute the one outcome** (Theorem `thm:distributed`).  Assume (R1) and
(R2), and let the steps `0 → 1 → ⋯ → m` of the machines be admissible.  Then for every `t ≤ m`
repairs lead from `P (d 0)` to `P (d t)` and `N(P (d t)) = N(P (d 0))`; and if `P (d m)` is
settled, it is `N(P (d 0))`. -/
theorem distributed (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x) (hlc : LocallyConfluent r)
    (P : D → X) (d : ℕ → D) (m : ℕ) (hadm : ∀ t < m, Admissible r P d t) :
    (∀ t ≤ m, ReflTransGen r (P (d 0)) (P (d t)) ∧
        outcome r μ hμ (P (d t)) = outcome r μ hμ (P (d 0))) ∧
      (IsNormalForm r (P (d m)) → P (d m) = outcome r μ hμ (P (d 0))) := by
  have hreach := reaches_of_admissible r P d m hadm
  refine ⟨fun t ht => ⟨hreach t ht, outcome_of_reaches r μ hμ hlc (hreach t ht)⟩, fun hs => ?_⟩
  exact outcome_unique r μ hμ hlc ⟨hreach m le_rfl, hs⟩

/-- **Every reading of a settled end is a reading of the outcome.**  Under the hypotheses of
`distributed`, if `P (d m)` is settled, every reading `M` of the observers has on it the value it
has on `N(P (d 0))`. -/
theorem distributed_reading (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x)
    (hlc : LocallyConfluent r) (P : D → X) (d : ℕ → D) (m : ℕ)
    (hadm : ∀ t < m, Admissible r P d t) (hs : IsNormalForm r (P (d m)))
    {α : Type*} (M : X → α) : M (P (d m)) = M (outcome r μ hμ (P (d 0))) :=
  congrArg M ((distributed r μ hμ hlc P d m hadm).2 hs)

/-- **Two runs from one start agree on everything observers read.**  Under (R1) and (R2), two
admissible runs, on any machines with any projections and of any lengths, that start from the same
joint state and end at settled joint states, end at the same joint state, so every reading has the
same value on both ends. -/
theorem two_runs_agree (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x) (hlc : LocallyConfluent r)
    {D' : Type*} (P : D → X) (d : ℕ → D) (m : ℕ) (P' : D' → X) (d' : ℕ → D') (m' : ℕ)
    (hadm : ∀ t < m, Admissible r P d t) (hadm' : ∀ t < m', Admissible r P' d' t)
    (hstart : P (d 0) = P' (d' 0)) (hs : IsNormalForm r (P (d m)))
    (hs' : IsNormalForm r (P' (d' m'))) {α : Type*} (M : X → α) :
    M (P (d m)) = M (P' (d' m')) := by
  have h1 := reaches_of_admissible r P d m hadm m le_rfl
  have h2 := reaches_of_admissible r P' d' m' hadm' m' le_rfl
  rw [← hstart] at h2
  exact congrArg M (newman_unique_nf r (terminating_of_measure r μ hμ) hlc ⟨h1, hs⟩ ⟨h2, hs'⟩)

end Runs

section Coarse

variable {X Y : Type*} (rs : X → X → Prop) (rr : Y → Y → Prop)

/-- **A repair morphism** from a finer system with repairs `rs` to a coarser one with repairs
`rr`: every fine repair `x → y` is sent to a run of coarse repairs, possibly empty, from `ρ x` to
`ρ y`, and settled fine states are sent to settled coarse states. -/
structure RepairMorphism (ρ : X → Y) : Prop where
  step : ∀ x y, rs x y → ReflTransGen rr (ρ x) (ρ y)
  settled : ∀ x, IsNormalForm rs x → IsNormalForm rr (ρ x)

/-- A repair morphism sends a run of fine repairs to a run of coarse repairs. -/
theorem runs_map {ρ : X → Y} (hρ : RepairMorphism rs rr ρ) {x y : X}
    (h : ReflTransGen rs x y) : ReflTransGen rr (ρ x) (ρ y) := by
  induction h with
  | refl => exact ReflTransGen.refl
  | tail _ hbc ih => exact ih.trans (hρ.step _ _ hbc)

/-- **Coarse reading of a settled end.**  If the coarse system satisfies (R1) and (R2) and `ρ` is a
repair morphism, then every settled state `y` that fine repairs reach from `x` is read coarsely as
the coarse outcome of `ρ x`. -/
theorem coarse_of_settled (μr : Y → ℕ) (hμr : ∀ x y, rr x y → μr y < μr x)
    (hlcr : LocallyConfluent rr) {ρ : X → Y} (hρ : RepairMorphism rs rr ρ) {x y : X}
    (hy : ReducesToNF rs x y) : ρ y = outcome rr μr hμr (ρ x) :=
  outcome_unique rr μr hμr hlcr ⟨runs_map rs rr hρ hy.1, hρ.settled y hy.2⟩

/-- **Settling commutes with coarse reading** (Theorem `thm:coarse`).  If the fine system satisfies
(R1), the coarse system satisfies (R1) and (R2), and `ρ` is a repair morphism, then
`ρ (N_s x) = N_r (ρ x)` for every fine state `x`. -/
theorem coarse (μs : X → ℕ) (hμs : ∀ x y, rs x y → μs y < μs x) (μr : Y → ℕ)
    (hμr : ∀ x y, rr x y → μr y < μr x) (hlcr : LocallyConfluent rr) {ρ : X → Y}
    (hρ : RepairMorphism rs rr ρ) (x : X) :
    ρ (outcome rs μs hμs x) = outcome rr μr hμr (ρ x) :=
  coarse_of_settled rs rr μr hμr hlcr hρ (outcome_spec rs μs hμs x)

end Coarse

end OPH.DistributedRuns

assert_no_sorry OPH.DistributedRuns.terminating_of_measure
assert_no_sorry OPH.DistributedRuns.exists_settled
assert_no_sorry OPH.DistributedRuns.outcome_unique
assert_no_sorry OPH.DistributedRuns.outcome_of_reaches
assert_no_sorry OPH.DistributedRuns.reaches_of_admissible
assert_no_sorry OPH.DistributedRuns.distributed
assert_no_sorry OPH.DistributedRuns.distributed_reading
assert_no_sorry OPH.DistributedRuns.two_runs_agree
assert_no_sorry OPH.DistributedRuns.runs_map
assert_no_sorry OPH.DistributedRuns.coarse_of_settled
assert_no_sorry OPH.DistributedRuns.coarse

#print axioms OPH.DistributedRuns.distributed
#print axioms OPH.DistributedRuns.distributed_reading
#print axioms OPH.DistributedRuns.two_runs_agree
#print axioms OPH.DistributedRuns.coarse
