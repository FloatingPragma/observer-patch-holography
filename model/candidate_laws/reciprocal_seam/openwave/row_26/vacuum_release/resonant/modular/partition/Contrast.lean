import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! On a five-owner orbit the diagonal expectation of an additive, rotationally
and reflection symmetric comparison is constant. Only the two signed
exchanges can change it. All costs below include the independently fixed
positive conversion from area to entropy. -/
namespace OPH.RimPartition

noncomputable def response (c₁ c₄ x y : ℝ) : ℝ := (c₁ * x + c₄ * y) / 2

/-- The two ordinary contrasts suffice for every linear combination. -/
theorem all_directions (β c₁ c₄ : ℝ) (hx : c₁ = β) (hy : c₄ = β) (x y : ℝ) :
    β * (-(x + y) / 2) + response c₁ c₄ x y = 0 := by
  rw [hx, hy]
  unfold response
  ring

/-- Conversely the two single-pair signals determine both contrasts. -/
theorem two_axes (β c₁ c₄ x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0)
    (first : β * (-x / 2) + response c₁ c₄ x 0 = 0)
    (second : β * (-y / 2) + response c₁ c₄ 0 y = 0) :
    c₁ = β ∧ c₄ = β := by
  unfold response at *
  have h : (c₁ - β) * x = 0 := by linarith
  have k : (c₄ - β) * y = 0 := by linarith
  exact ⟨sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right hx),
    sub_eq_zero.mp ((mul_eq_zero.mp k).resolve_right hy)⟩

/-- Agreement for one equal mixture cannot replace either single-pair test. -/
theorem blind_mixture (β d t : ℝ) :
    β * (-t) + response (β + d) (β - d) t t = 0 ∧
    β * (-t / 2) + response (β + d) (β - d) t 0 = d*t/2 := by
  unfold response
  constructor <;> ring

assert_no_sorry all_directions
assert_no_sorry two_axes
assert_no_sorry blind_mixture
end OPH.RimPartition
