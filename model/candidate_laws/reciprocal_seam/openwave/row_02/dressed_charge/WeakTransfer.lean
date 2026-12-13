import Lean

/-!
Contrasts of total odd counts on the twelve matched exchanges. All four
functions below include the common denominator 64. The offset is arbitrary.
The measurements determine the visibility, which need only be nonzero.
-/
namespace ReciprocalSeam.WeakTransfer
open Lean.Grind

variable {F : Type} [CommRing F]

def contrast (η : F) (f : F → F) : F :=
  η * (5*f 0 - 18*f 1 + 24*f 2 - 14*f 3 + 3*f 4)

theorem low (η a b : F) :
    contrast η (fun _ => 1) = 0 ∧
    contrast η (fun x => a + b*x) = 0 ∧
    contrast η (fun x => (a + b*x)^2) = 0 := by
  simp [contrast]
  grind

theorem third (η a b : F) :
    contrast η (fun x => (a + b*x)^3) = -12*η*b^3 := by
  simp [contrast]
  grind

/-- Three arbitrary spectral values, with arbitrary signed weights.
The annihilating cubic determines the third moment from the first three. -/
theorem three (x y z u v w : F)
    (h₀ : u + v + w = 0)
    (h₁ : u*x + v*y + w*z = 0)
    (h₂ : u*x^2 + v*y^2 + w*z^2 = 0) :
    u*x^3 + v*y^3 + w*z^3 = 0 := by
  have recurrence :
      u*x^3 + v*y^3 + w*z^3 =
      (x+y+z)*(u*x^2 + v*y^2 + w*z^2) -
      (x*y+x*z+y*z)*(u*x + v*y + w*z) + x*y*z*(u+v+w) := by grind
  rw [recurrence, h₂, h₁, h₀]
  grind

/-- The measured first three contrasts and a resolved third moment
exclude a description supported on at most three common prices. -/
theorem excludes (η a b x y z u v w : F)
    (vis : -12*η*b^3 ≠ 0)
    (h₀ : u + v + w = contrast η (fun _ => 1))
    (h₁ : u*x + v*y + w*z = contrast η (fun t => a + b*t))
    (h₂ : u*x^2 + v*y^2 + w*z^2 = contrast η (fun t => (a + b*t)^2))
    (h₃ : u*x^3 + v*y^3 + w*z^3 = contrast η (fun t => (a + b*t)^3)) :
    False := by
  obtain ⟨p, q, r⟩ := low η a b
  rw [p] at h₀
  rw [q] at h₁
  rw [r] at h₂
  rw [third, three x y z u v w h₀ h₁ h₂] at h₃
  exact vis h₃.symm

open OrderedRing

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- At three prices in [0,12] the sum is in [0,36] and the sum of
pair products in [0,432]. Contrasts here are in millionths. -/
theorem finite (a b m₁ m₂ m₃ : F)
    (an : 0 ≤ a) (ah : a ≤ 36) (bn : 0 ≤ b) (bh : b ≤ 432)
    (h₁ : m₁ ≤ 100) (h₂ : -1200 ≤ m₂) (h₃ : m₃ < -150000) :
    m₃ ≠ a*m₂ - b*m₁ := by
  have p : 0 ≤ a*(m₂+1200) := mul_nonneg an (by grind)
  have q : 0 ≤ b*(100-m₁) := mul_nonneg bn (by grind)
  grind

end ReciprocalSeam.WeakTransfer
