import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Defs
import Mathlib.Tactic.Linarith

namespace ReciprocalSeam.SettledMatter

variable {Site : Type*} [DecidableEq Site]

abbrev Loads (Site : Type*) := Site → Fin 3
abbrev Seam (Site : Type*) := Site × Site

def strict (s : Loads Site) (e : Seam Site) : Prop :=
  (s e.1 = 0 ∧ s e.2 = 2) ∨ (s e.1 = 2 ∧ s e.2 = 0)

instance (s : Loads Site) (e : Seam Site) : Decidable (strict s e) := by
  unfold strict
  infer_instance

def repair (s : Loads Site) (e : Seam Site) (x : Site) : Fin 3 :=
  if strict s e ∧ (x = e.1 ∨ x = e.2) then 1 else s x

theorem extreme_was_present (s : Loads Site) (e : Seam Site) (x : Site)
    {v : Fin 3} (extreme : v ≠ 1) (hv : repair s e x = v) : s x = v := by
  unfold repair at hv
  split at hv
  · exact False.elim (extreme hv.symm)
  · exact hv

theorem strict_was_present (s : Loads Site) (e f : Seam Site)
    (h : strict (repair s e) f) : strict s f := by
  rcases h with ⟨h₁,h₂⟩ | ⟨h₁,h₂⟩
  · exact Or.inl ⟨extreme_was_present s e f.1 (by decide) h₁,
                  extreme_was_present s e f.2 (by decide) h₂⟩
  · exact Or.inr ⟨extreme_was_present s e f.1 (by decide) h₁,
                  extreme_was_present s e f.2 (by decide) h₂⟩

theorem serviced_is_quiet (s : Loads Site) (e : Seam Site) :
    ¬ strict (repair s e) e := by
  intro h
  have hs := strict_was_present s e e h
  have left : repair s e e.1 = 1 := by simp [repair,hs]
  have right : repair s e e.2 = 1 := by simp [repair,hs]
  simp [strict,left,right] at h

theorem fold_strict_was_present (s : Loads Site) (es : List (Seam Site)) (f : Seam Site)
    (h : strict (es.foldl repair s) f) : strict s f := by
  induction es generalizing s with
  | nil => exact h
  | cons e es ih => exact strict_was_present s e f (ih _ h)

/-- Every edge serviced at least once is quiet after a common complete sweep. -/
theorem sweep_quiet (s : Loads Site) (es : List (Seam Site)) {e : Seam Site} (mem : e ∈ es) :
    ¬ strict (es.foldl repair s) e := by
  induction es generalizing s with
  | nil => simp at mem
  | cons f es ih =>
    rcases List.mem_cons.mp mem with eq | rest
    · subst f
      exact fun h => serviced_is_quiet s e (fold_strict_was_present _ es e h)
    · exact ih _ rest

/-- A field-only bijection preserves every reduced matter matrix element, also
for matter entangled with the field. The finite indices can enumerate the
occupied field words before and after any finite number of reversible steps. -/
theorem unread_field_preserves_matter {Matter Before After : Type*}
    [Fintype Before] [Fintype After] (u : After ≃ Before) (ψ : Matter → Before → ℂ)
    (x y : Matter) :
    ∑ f : After, ψ x (u f) * star (ψ y (u f)) =
    ∑ f : Before, ψ x f * star (ψ y f) :=
  Equiv.sum_comp u (fun f => ψ x f * star (ψ y f))

/-- On a common positive-energy branch equal frequencies at rest and a
nonzero momentum exclude a positive-slope Klein–Gordon identification. -/
theorem flat_excludes_positive_slope {ω₀ ω₁ k c : ℝ} (flat : ω₁ = ω₀)
    (momentum : k ≠ 0) (speed : c ≠ 0) : ω₁ ^ 2 ≠ c ^ 2 * k ^ 2 + ω₀ ^ 2 := by
  rw [flat]
  have pos : 0 < c ^ 2 * k ^ 2 := mul_pos (sq_pos_of_ne_zero speed) (sq_pos_of_ne_zero momentum)
  linarith

end ReciprocalSeam.SettledMatter
