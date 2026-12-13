import Lean

/-!
The calibration tested here is common to three preparations. The exposure,
choice of cut and identification of inverse curvature with inertia are inputs.
A uniform contribution to any signed charge or any material load is allowed.
-/
namespace ReciprocalSeam.WeakMouth
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

/-- Opposite signs of the same linear contrast exclude every positive
scale and every additive constant. No inversion of measured quantities. -/
theorem incompatible (e₀ e₁ e₂ m₀ m₁ m₂ : F)
    (work : e₂-e₁ < 10*(e₁-e₀))
    (inverse : 10*(m₁-m₀) < m₂-m₁) :
    ¬ ∃ c z : F, 0 < c ∧ e₀ = c*m₀ + z ∧ e₁ = c*m₁ + z ∧ e₂ = c*m₂ + z := by
  rintro ⟨c, z, hc, h₀, h₁, h₂⟩
  have pos : 0 < c*((m₂-m₁)-10*(m₁-m₀)) := mul_pos hc (by grind)
  have link : c*((m₂-m₁)-10*(m₁-m₀)) = (e₂-e₁)-10*(e₁-e₀) := by
    rw [h₀, h₁, h₂]
    grind
  grind

/-- Outward bounds common to either charge counter or work meter
and either neutral transition paying the middle bill. -/
theorem reported (e₀ e₁ e₂ m₀ m₁ m₂ : F)
    (low : 1000*e₀ ≤ 2040) (mid : 2997 ≤ 1000*e₁) (high : 1000*e₂ ≤ 5203)
    (first : 300 ≤ m₀) (second : m₁ ≤ 1600) (third : 60000 ≤ m₂) :
    ¬ ∃ c z : F, 0 < c ∧ e₀ = c*m₀ + z ∧ e₁ = c*m₁ + z ∧ e₂ = c*m₂ + z :=
  incompatible e₀ e₁ e₂ m₀ m₁ m₂ (by grind) (by grind)

end ReciprocalSeam.WeakMouth
