import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for the paired diamond comparison. The tip calibration,
the volume and stress responses, and a common offset at fixed tip ratio are
hypotheses. The constant p stands for π. No geometric variation is derived. -/

namespace ReciprocalSeam.DiamondResponse

noncomputable section

def fraction (q : ℝ) : ℝ := (q - 1) / (q + 1)

def radius (x q : ℝ) : ℝ := x * (q - 1) / 2

theorem positive {x q : ℝ} (hx : 0 < x) (hq : 1 < q) :
    0 < radius x q ∧ 0 < fraction q ∧ fraction q < 1 := by
  have hp : 0 < q - 1 := sub_pos.mpr hq
  have hd : 0 < q + 1 := by linarith
  unfold radius fraction
  refine ⟨by positivity, by positivity, (div_lt_one hd).mpr ?_⟩
  linarith

theorem reduction {q : ℝ} (hq : 1 < q) :
    -(q-1)^4/16 + (fraction q)^3 * (q^4-1)/8 =
      (q-1)^4 * (fraction q)^2/16 := by
  have hd : 0 < q + 1 := by linarith
  unfold fraction
  field_simp
  ring

theorem scaled (x : ℝ) {q : ℝ} (hq : 1 < q) :
    -(radius x q)^4 + (fraction q)^3 * ((q*x)^4 - x^4)/8 =
      (radius x q)^4 * (fraction q)^2 := by
  have h := congrArg (fun z : ℝ => x^4 * z) (reduction hq)
  unfold radius
  linear_combination h

theorem normalization (p R a : ℝ) {η α : ℝ} (hη : 0 < η)
    (hα : α = p / (15 * η)) :
    3*η * (8*p/3 * α * R^4 * a^2) = a^2 * (8*p^2/15 * R^4) := by
  rw [hα]
  field_simp

theorem two {a η offset F₀ F₁ S₀ S₁ : ℝ} (hη : 0 < η)
    (h₀ : F₀ = a^2 * S₀ / (3*η) + offset)
    (h₁ : F₁ = a^2 * S₁ / (3*η) + offset) :
    3*η * (F₁-F₀) = a^2 * (S₁-S₀) := by
  rw [h₀, h₁]
  field_simp
  ring

/-- A third size tests a common response with no division by measured differences. -/
theorem three {a η offset F₀ F₁ F₂ S₀ S₁ S₂ : ℝ} (hη : 0 < η)
    (h₀ : F₀ = a^2 * S₀ / (3*η) + offset)
    (h₁ : F₁ = a^2 * S₁ / (3*η) + offset)
    (h₂ : F₂ = a^2 * S₂ / (3*η) + offset) :
    (F₂-F₀)*(S₁-S₀) = (F₁-F₀)*(S₂-S₀) := by
  have hp : 0 < 3*η := by positivity
  apply mul_left_cancel₀ hp.ne'
  rw [← mul_assoc, ← mul_assoc, two hη h₀ h₂, two hη h₀ h₁]
  ring

assert_no_sorry positive
assert_no_sorry reduction
assert_no_sorry scaled
assert_no_sorry normalization
assert_no_sorry two
assert_no_sorry three

end
end ReciprocalSeam.DiamondResponse
