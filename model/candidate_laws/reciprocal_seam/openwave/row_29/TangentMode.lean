import Mathlib

namespace ReciprocalSeam.TangentMode

/-! # One propagating electric channel on the regular dual chart

The two vertex divergences in a translated honeycomb chart are the sum
of the three outgoing seam values and minus the sum after translation
by the inverse Fourier phases `u, v`. Dividing the face boundary column
by its overall phase gives `(u-v, v-1, 1-u)`.
-/

theorem face_boundary_has_zero_divergence (u v : ℂ) :
    (u-v) + (v-1) + (1-u) = 0 ∧
    (u-v) + u*(v-1) + v*(1-u) = 0 := by
  constructor <;> ring

theorem every_transverse_reading_is_one_face_mode (u v x₀ x₁ x₂ : ℂ)
    (hk : u ≠ 1 ∨ v ≠ 1) (hA : x₀ + x₁ + x₂ = 0)
    (hB : x₀ + u*x₁ + v*x₂ = 0) :
    ∃ s : ℂ, x₀ = s*(u-v) ∧ x₁ = s*(v-1) ∧ x₂ = s*(1-u) := by
  have hx : (1-u)*x₁ = (v-1)*x₂ := by linear_combination hA - hB
  by_cases hu : u = 1
  · subst u
    have hv : v ≠ 1 := hk.resolve_left (fun h => h rfl)
    have hnonzero : v-1 ≠ 0 := sub_ne_zero.mpr hv
    have hx₂ : x₂ = 0 := by
      have hprod : (v-1)*x₂ = 0 := by simpa using hx.symm
      exact (mul_eq_zero.mp hprod).resolve_left hnonzero
    have hx₁ : x₁ = x₁/(v-1)*(v-1) := by field_simp
    refine ⟨x₁/(v-1), ?_, hx₁, by simp [hx₂]⟩
    calc
      x₀ = -(x₁ + x₂) := by linear_combination hA
      _ = -x₁ := by rw [hx₂, add_zero]
      _ = -(x₁/(v-1)*(v-1)) := congrArg Neg.neg hx₁
      _ = x₁/(v-1)*(1-v) := by ring
  · have hnonzero : 1-u ≠ 0 := sub_ne_zero.mpr (Ne.symm hu)
    have hx₂ : x₂ = x₂/(1-u)*(1-u) := by field_simp
    have hx₁ : x₁ = x₂/(1-u)*(v-1) := by
      field_simp
      linear_combination hx
    refine ⟨x₂/(1-u), ?_, hx₁, hx₂⟩
    calc
      x₀ = -(x₁ + x₂) := by linear_combination hA
      _ = -(x₂/(1-u)*(v-1) + x₂/(1-u)*(1-u)) :=
        congrArg₂ (fun a b : ℂ => -(a+b)) hx₁ hx₂
      _ = x₂/(1-u)*(u-v) := by ring

end ReciprocalSeam.TangentMode
