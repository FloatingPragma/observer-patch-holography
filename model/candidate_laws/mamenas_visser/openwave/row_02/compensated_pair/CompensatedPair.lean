import Mathlib.Tactic

namespace OPH.MamenasVisser.CompensatedPair

def rect {A B : Type} (e : A → B → ℝ) (a₀ a₁ : A) (b₀ b₁ : B) : ℝ :=
  e a₁ b₁ - e a₀ b₁ - e a₁ b₀ + e a₀ b₀

/-- Independent address costs and a phase common to the fixed inventory
cancel from the four observer comparisons. -/
theorem one_wing_costs_cancel {A B : Type}
    (e : A → B → ℝ) (f : A → ℝ) (g : B → ℝ) (h : ℝ)
    (a₀ a₁ : A) (b₀ b₁ : B) :
    rect (fun a b => e a b + f a + g b + h) a₀ a₁ b₀ b₁ = rect e a₀ a₁ b₀ b₁ := by
  unfold rect
  ring

/-- A consistent comparison grid determines the joint placement effect
up to a choice of one-wing reference on each side. -/
theorem reconstruct {A B : Type} (e : A → B → ℝ) (a₀ a : A) (b₀ b : B) :
    e a b = e a b₀ + (e a₀ b - e a₀ b₀) + rect e a₀ a b₀ b := by
  unfold rect
  ring

theorem zero_anchored_implies_separable {A B : Type} (e : A → B → ℝ)
    (a₀ : A) (b₀ : B) (zero : ∀ a b, rect e a₀ a b₀ b = 0) :
    ∃ f : A → ℝ, ∃ g : B → ℝ, ∀ a b, e a b = f a + g b := by
  refine ⟨fun a => e a b₀, fun b => e a₀ b - e a₀ b₀, ?_⟩
  intro a b
  simpa [zero] using reconstruct e a₀ a b₀ b

/-- The same complete phase table can be assigned to an active pair or
to its two compensators plus independent one-wing costs. -/
theorem active_and_compensator_alias (a b : Bool) (u : ℝ) :
    (if a && b then u else 0) =
      (if !a && !b then u else 0) + (if a then u else 0) + (if b then u else 0) - u := by
  cases a <;> cases b <;> simp

/-- In calibrated work units the three interactions containing a reference
are the terms needed to turn the compensated observation into a bound on
the work of the active pair. -/
theorem active_pair_bound (active left right parked observed drift a b c : ℝ)
    (contrast : observed = active - left - right + parked)
    (measurement : |observed| ≤ drift)
    (left_reference : |left| ≤ a) (right_reference : |right| ≤ b)
    (parked_reference : |parked| ≤ c) :
    |active| ≤ drift + a + b + c := by
  obtain ⟨h₁, h₂⟩ := abs_le.mp measurement
  obtain ⟨h₃, h₄⟩ := abs_le.mp left_reference
  obtain ⟨h₅, h₆⟩ := abs_le.mp right_reference
  obtain ⟨h₇, h₈⟩ := abs_le.mp parked_reference
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end OPH.MamenasVisser.CompensatedPair
