import Mathlib.Tactic
import Mathlib.Data.Complex.Basic

namespace OPH.MamenasVisser.GatewayColour

noncomputable section

variable {α : Type*}
abbrev Wave (α : Type*) := α → α → α → ℂ

def minus12 (f : Wave α) : Wave α := fun a b c => (f a b c - f b a c) / 2
def minus23 (f : Wave α) : Wave α := fun a b c => (f a b c - f a c b) / 2
def cycle (f : Wave α) : Wave α := minus23 (minus12 f)
def exterior (f : Wave α) : Wave α := fun a b c =>
  (f a b c + f b c a + f c a b - f b a c - f a c b - f c b a) / 6

/-- Two negative exchanges project onto the exterior component with a finite
remaining amplitude. This identity applies to every internal alphabet. -/
theorem two_cycles (f : Wave α) (a b c : α) :
    cycle (cycle f) a b c = (3 * exterior f a b c + cycle f a b c) / 4 := by
  simp only [cycle, minus12, minus23, exterior]
  ring

theorem preserve_exterior (f : Wave α) (a b c : α) :
    cycle (exterior f) a b c = exterior f a b c ∧
    exterior (cycle f) a b c = exterior f a b c := by
  constructor <;> simp only [cycle, minus12, minus23, exterior] <;> ring

/-- C†C = A + (P12 - A)/4, where C=P23 P12. Each minus operator is a
self-adjoint projector in the coordinate inner product. -/
theorem sandwich (f : Wave α) (a b c : α) :
    minus12 (minus23 (minus12 f)) a b c =
      (3 * exterior f a b c + minus12 f a b c) / 4 := by
  simp only [minus12, minus23, exterior]
  ring

/-- Invert two success frequencies and give the independent six-cycle
prediction under the finite exchange identity. -/
theorem extrapolate (w d p₁ p₂ p₆ : ℝ) (h₁ : p₁ = w+d)
    (h₂ : p₂ = w+d/16) (h₆ : p₆ = w+d/16^5) :
    w = (16*p₂-p₁)/15 ∧ p₆ = ((16-1/16^4)*p₂-(1-1/16^4)*p₁)/15 := by
  rw [h₁, h₂, h₆]
  constructor <;> ring

end
end OPH.MamenasVisser.GatewayColour
