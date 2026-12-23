import ObserverPatchHolography.CoreAxioms
import InformationProjection.GlobalObjective

/-! A fixed expectation of the log density ratio suffices for the KL gap.
For example, scheduled trials can have prescribed individual marginals
without independence in the competing law. The public interface and
support argument are separate hypotheses. -/
namespace Crossing.Hinge.Projection
open OPH.Thermodynamics
set_option autoImplicit false
noncomputable section

def law {B : Type} [Fintype B] (q : B → ℝ) : Prop :=
  (∀ x, 0 ≤ q x) ∧ ∑ x, q x = 1

structure Cover (X B H : Type) [Fintype B] where
  allowed : X → Prop
  marginal : X → H → B → ℝ
  normalized : ∀ x, allowed x → ∀ h, law (marginal x h)
  determines : ∀ x y, allowed x → allowed y →
    (∀ h, marginal x h = marginal y h) → x = y
  actual : X
  valid : allowed actual
  raw : H → B → ℝ
  reference : ∀ h, law (raw h)
  support : ∀ x, allowed x → ∀ h b,
    marginal actual h b = 0 → marginal x h b = 0
  dominates : ∀ h b, marginal actual h b ≠ 0 → raw h b ≠ 0
  fixed : ∀ x, allowed x → ∀ h,
    ∑ b, marginal x h b * Real.log (marginal actual h b / raw h b)
      = ∑ b, marginal actual h b * Real.log (marginal actual h b / raw h b)
  weight : H → ℝ
  active : ∀ h, 0 < weight h

variable {X B H : Type} [Fintype B] (c : Cover X B H)

theorem gap (x : X) (hx : c.allowed x) (h : H) :
    kl (c.marginal x h) (c.raw h) =
    kl (c.marginal x h) (c.marginal c.actual h) + kl (c.marginal c.actual h) (c.raw h) := by
  have term (b : B) : klTerm (c.marginal x h b) (c.raw h b) =
      klTerm (c.marginal x h b) (c.marginal c.actual h b) +
        c.marginal x h b * Real.log (c.marginal c.actual h b / c.raw h b) := by
    by_cases e : c.marginal x h b = 0
    · simp [e]
    have pos : c.marginal c.actual h b ≠ 0 := fun z => e (c.support x hx h b z)
    have raw := c.dominates h b pos
    rw [klTerm_of_pos e, klTerm_of_pos e, Real.log_div e raw,
        Real.log_div e pos, Real.log_div pos raw]
    ring
  unfold kl
  simp_rw [term]
  rw [Finset.sum_add_distrib, c.fixed x hx h]
  congr 1
  apply Finset.sum_congr rfl
  intro b _
  by_cases e : c.marginal c.actual h b = 0
  · simp [e]
  · rw [klTerm_of_pos e]

variable [Fintype H]
def cost (x : X) : ℝ := ∑ h, c.weight h * kl (c.marginal x h) (c.raw h)

theorem strict (x : X) (hx : c.allowed x) (ne : x ≠ c.actual) :
    cost c c.actual < cost c x := by
  classical
  have witness : ∃ h, c.marginal x h ≠ c.marginal c.actual h := by
    by_contra! same
    exact ne (c.determines x c.actual hx c.valid same)
  have norm (h : H) := c.normalized x hx h
  have base (h : H) := c.normalized c.actual c.valid h
  unfold cost
  apply Finset.sum_lt_sum
  · intro h _
    have nonneg := kl_nonneg _ _ (norm h).1 (base h).1
      (c.support x hx h) ((norm h).2.trans (base h).2.symm)
    apply mul_le_mul_of_nonneg_left _ (c.active h).le
    rw [gap c x hx h]
    linarith
  · obtain ⟨h, diff⟩ := witness
    refine ⟨h, Finset.mem_univ _, ?_⟩
    have pos := OPH.InformationProjection.kl_pos_of_ne _ _ (norm h).1 (base h).1
      (c.support x hx h) ((norm h).2.trans (base h).2.symm) diff
    apply mul_lt_mul_of_pos_left _ (c.active h)
    rw [gap c x hx h]
    linarith

variable [DecidableEq H]
def spec : OPH.CoreAxioms.InfoProjectionSpec X (B → ℝ) H where
  feasible := c.allowed
  restrict := c.marginal
  reference := c.raw
  cover := Finset.univ
  cover_state_determining := by
    intro x y hx hy eq
    exact c.determines x y hx hy (fun h => eq h (Finset.mem_univ _))
  weight := c.weight
  weight_positive := fun h _ => c.active h
  localDivergence := kl
  divergence := cost c
  divergence_is_weighted := fun _ => rfl
  realized := c.actual
  realized_feasible := c.valid
  realized_minimal := by
    intro x hx
    by_cases e : x = c.actual
    · exact le_of_eq (congrArg (cost c) e.symm)
    · exact (strict c x hx e).le
  realized_unique := by
    intro x hx eq
    by_contra ne
    exact (strict c x hx ne).ne' eq
#print axioms gap
#print axioms strict
#print axioms spec
end
end Crossing.Hinge.Projection
