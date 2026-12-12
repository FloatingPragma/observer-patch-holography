import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Compact response and exterior forecast for two strict writes. -/
namespace OPH.CompactCharge.TwoWrites
set_option autoImplicit false

/-- In units of three thirds, the equal firing pulse is e, the rim
difference is c. The measured incidences give Cᵀe = Au and Cᵀc = 6Au.
After a kick, the flux stays on Au. The drift adds only c. -/
theorem confined {Seam Face : Type}
    (curl : (Seam → ℝ) → (Face → ℝ)) (drift : (Face → ℝ) → (Seam → ℝ))
    (e c : Seam → ℝ) (u : Face → ℝ)
    (kick : ∀ a : ℝ, curl (fun i => e i + a*c i) = fun f => (1+6*a)*u f)
    (push : ∀ b : ℝ, drift (fun f => b*u f) = fun i => b*c i)
    (E : ℕ → Seam → ℝ) (B : ℕ → Face → ℝ)
    (e₀ : E 0 = e) (b₀ : B 0 = fun _ => 0)
    (stepB : ∀ n f, B (n+1) f = B n f - curl (E n) f / 3)
    (stepE : ∀ n i, E (n+1) i = E n i + drift (B (n+1)) i / 3)
    (n : ℕ) :
    ∃ a b : ℝ, E n = (fun i => e i + a*c i) ∧ B n = (fun f => b*u f) := by
  induction n with
  | zero => exact ⟨0, 0, by simpa using e₀, by simpa using b₀⟩
  | succ n ih =>
    obtain ⟨a,b,he,hb⟩ := ih
    let d := b-(1+6*a)/3
    have h : B (n+1) = fun f => d*u f := by
      funext f
      rw [stepB, hb, he, kick]
      dsimp [d]
      ring
    refine ⟨a+d/3,d,?_,h⟩
    funext i
    rw [stepE, he, h, push]
    ring

/-- The projected energy is inferred from a calibrated squared signal.
Allow any common agreement probability with both write marginals fair. -/
theorem energy {p : ℝ} (hp : 0 ≤ p) :
    let q := p/2*(6^2/432) + (1-p)*(3^2/432)
    let darkCorrected := (1-p)/27^2
    let raw := ((1-p)/4*5+(1+p)/4)/27^2
    q = (1+p)/48 ∧ 0 < q ∧
    q = (2-729*darkCorrected)/48 ∧ q = (5/2-729*raw)/48 := by
  dsimp
  refine ⟨by ring, ?_, by ring, by ring⟩
  linarith

/-- Half-weights for agreements and disagreements. The two prices are
log 2 and log 3. Equal prices on the full words cancel. -/
theorem slopes (l₂ l₃ : ℝ) :
    (2*(1/2)*(2*l₂) - l₂ = l₂) ∧
    (l₂ - 2*(1/2)*(2*l₂) = -l₂) ∧
    (2*(1/4)*(3*l₂-l₃) - 2*(1/4)*(3*l₂) = -l₃/2) ∧
    (4*(1/4)*(3*l₂) - 4*(1/4)*(3*l₂) = 0) := by
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

assert_no_sorry confined
assert_no_sorry energy
assert_no_sorry slopes

end OPH.CompactCharge.TwoWrites
