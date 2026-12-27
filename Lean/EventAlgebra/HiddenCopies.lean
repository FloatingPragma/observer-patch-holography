import EventAlgebra.IndependentRepairs
import Mathlib.Algebra.Group.Action.Basic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# One outcome up to hidden details

WHAT IS READ.  A set `X` of joint states with a step relation `r` (a repair leads from `x` to `y`),
and a group `Γ` that acts on the states in a way that no shared page shows.  Two states are copies
of each other (`Copy Γ x x'`) when some `γ ∈ Γ` leads from one to the other.  Runs and complete runs
are those of `EventAlgebra/IndependentRepairs.lean`.

WHAT IS ASSUMED.
* (R1): a measure `μ` that every step lowers.
* Every repair can be copied: if `x → y` and `γ ∈ Γ`, then `γ • x → δ • y` for some `δ ∈ Γ`.
* (R2) up to copies: if `x → y` and `x → z`, then runs lead from `y` to `w` and from `z` to `w'`,
  and `w'` is a copy of `w`.
The paper also assumes that copies have the same measure.  The proof below does not use it.

WHAT IS PROVED (Theorem "One outcome up to hidden details").
* `copy_end`: all complete runs from all copies of `x` end at copies of one state.
* `reading_end`: every reading that has the same value on copies has one value at the end.

The proof is the induction of Newman's lemma, carried out on states up to copies.  A step is a unit
of work.  No statement uses a time of any observer.
-/

namespace OPH.HiddenCopies

open Relation OPH.IndependentRepairs

variable {X : Type*} (Γ : Type*) [Group Γ] [MulAction Γ X]

/-- `x'` is a copy of `x`: some hidden change `γ ∈ Γ` leads from `x` to `x'`. -/
def Copy (x x' : X) : Prop := ∃ γ : Γ, γ • x = x'

variable {Γ}

/-- Every state is a copy of itself. -/
theorem Copy.refl (x : X) : Copy Γ x x := ⟨1, one_smul Γ x⟩

/-- If `x'` is a copy of `x`, then `x` is a copy of `x'`. -/
theorem Copy.symm {x x' : X} (h : Copy Γ x x') : Copy Γ x' x := by
  obtain ⟨γ, rfl⟩ := h
  exact ⟨γ⁻¹, inv_smul_smul γ x⟩

/-- A copy of a copy is a copy. -/
theorem Copy.trans {x x' x'' : X} (h₁ : Copy Γ x x') (h₂ : Copy Γ x' x'') : Copy Γ x x'' := by
  obtain ⟨γ, rfl⟩ := h₁
  obtain ⟨δ, rfl⟩ := h₂
  exact ⟨δ * γ, mul_smul δ γ x⟩

variable {r : X → X → Prop}

/-- A chain of steps is a run of some length. -/
theorem run_of_reflTransGen {x y : X} (h : ReflTransGen r x y) : ∃ n, Run r x n y := by
  induction h using ReflTransGen.head_induction_on with
  | refl => exact ⟨0, Run.nil _⟩
  | head hxy _ ih =>
    obtain ⟨n, hn⟩ := ih
    exact ⟨n + 1, Run.cons hxy hn⟩

/-- Two runs one after the other are a run. -/
theorem run_append {x y z : X} {n l : ℕ} (h₁ : Run r x n y) (h₂ : Run r y l z) :
    Run r x (n + l) z := by
  induction h₁ with
  | nil x => rw [Nat.zero_add]; exact h₂
  | cons hxy _ ih =>
    rw [Nat.add_right_comm]
    exact Run.cons hxy (ih h₂)

/-- Along a chain of steps that each lower the measure, the measure does not rise. -/
theorem measure_le (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x) {x y : X}
    (h : ReflTransGen r x y) : μ y ≤ μ x := by
  induction h with
  | refl => exact le_rfl
  | tail _ hbc ih => exact (Nat.le_of_lt (hμ _ _ hbc)).trans ih

/-- If repairs can be copied, a state with no repair has copies with no repair. -/
theorem settled_copy (hcopy : ∀ x y (γ : Γ), r x y → ∃ δ : Γ, r (γ • x) (δ • y)) {x x' : X}
    (hx : Copy Γ x x') (hs : Settled r x) : Settled r x' := by
  intro y hy
  obtain ⟨γ, rfl⟩ := hx
  obtain ⟨δ, hδ⟩ := hcopy _ _ γ⁻¹ hy
  rw [inv_smul_smul] at hδ
  exact hs _ hδ

/-- **One outcome up to hidden details.**  Let every step lower the measure `μ`, let every repair
be copied, and let two steps from one state be joined up to copies.  Then all complete runs from
all copies of `x` end at copies of one state. -/
theorem copy_end (μ : X → ℕ) (hμ : ∀ x y, r x y → μ y < μ x)
    (hcopy : ∀ x y (γ : Γ), r x y → ∃ δ : Γ, r (γ • x) (δ • y))
    (hjoin : ∀ x y z, r x y → r x z →
      ∃ w w', ReflTransGen r y w ∧ ReflTransGen r z w' ∧ Copy Γ w w')
    {x x' z z' : X} {n n' : ℕ} (hx : Copy Γ x x') (h₁ : Run r x n z) (s₁ : Settled r z)
    (h₂ : Run r x' n' z') (s₂ : Settled r z') : Copy Γ z z' := by
  suffices h : ∀ m, ∀ x, μ x < m → ∀ x', Copy Γ x x' → ∀ n z n' z', Run r x n z → Settled r z →
      Run r x' n' z' → Settled r z' → Copy Γ z z' from
    h _ x (Nat.lt_succ_self _) x' hx n z n' z' h₁ s₁ h₂ s₂
  intro m
  induction m with
  | zero => exact fun x hx => absurd hx (Nat.not_lt_zero _)
  | succ m ih =>
    intro x hxm x' hx n z n' z' h1 s1 h2 s2
    cases h1 with
    | nil =>
      cases h2 with
      | nil => exact hx
      | cons hxy _ => exact absurd hxy (settled_copy hcopy hx s1 _)
    | cons hxy r1 =>
      cases h2 with
      | nil => exact absurd hxy (settled_copy hcopy hx.symm s2 _)
      | cons hxy' r2 =>
        rename_i y _ y' _
        -- copy the first step of the second run back to `x`
        obtain ⟨γ, rfl⟩ := hx
        obtain ⟨δ, hδ⟩ := hcopy _ _ γ⁻¹ hxy'
        rw [inv_smul_smul] at hδ
        obtain ⟨w, w', hyw, hw', hww'⟩ := hjoin _ _ _ hxy hδ
        obtain ⟨k, hk⟩ := run_of_reflTransGen hyw
        obtain ⟨k', hk'⟩ := run_of_reflTransGen hw'
        obtain ⟨l, v, hv, sv⟩ := exists_complete μ hμ w
        obtain ⟨l', v', hv', sv'⟩ := exists_complete μ hμ w'
        have hy := hμ _ _ hxy
        have hy'' := hμ _ _ hδ
        have hw := measure_le μ hμ hyw
        have c1 : Copy Γ z v :=
          ih y (by omega) y (Copy.refl y) _ _ _ _ r1 s1 (run_append hk hv) sv
        have c2 : Copy Γ v v' := ih w (by omega) w' hww' _ _ _ _ hv sv hv' sv'
        have c3 : Copy Γ v' z' :=
          ih (δ • y') (by omega) y' ⟨δ⁻¹, inv_smul_smul δ y'⟩ _ _ _ _ (run_append hk' hv') sv'
            r2 s2
        exact (c1.trans c2).trans c3

/-- **Every reading that has the same value on copies has one value at the end.** -/
theorem reading_end {β : Type*} (φ : X → β) (hφ : ∀ (γ : Γ) x, φ (γ • x) = φ x) (μ : X → ℕ)
    (hμ : ∀ x y, r x y → μ y < μ x)
    (hcopy : ∀ x y (γ : Γ), r x y → ∃ δ : Γ, r (γ • x) (δ • y))
    (hjoin : ∀ x y z, r x y → r x z →
      ∃ w w', ReflTransGen r y w ∧ ReflTransGen r z w' ∧ Copy Γ w w')
    {x x' z z' : X} {n n' : ℕ} (hx : Copy Γ x x') (h₁ : Run r x n z) (s₁ : Settled r z)
    (h₂ : Run r x' n' z') (s₂ : Settled r z') : φ z = φ z' := by
  obtain ⟨γ, rfl⟩ := copy_end μ hμ hcopy hjoin hx h₁ s₁ h₂ s₂
  exact (hφ γ z).symm

end OPH.HiddenCopies

assert_no_sorry OPH.HiddenCopies.copy_end
assert_no_sorry OPH.HiddenCopies.reading_end

#print axioms OPH.HiddenCopies.copy_end
#print axioms OPH.HiddenCopies.reading_end
