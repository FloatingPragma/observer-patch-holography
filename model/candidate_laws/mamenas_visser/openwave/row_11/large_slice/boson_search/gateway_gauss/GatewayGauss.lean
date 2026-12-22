import Mathlib.Algebra.Order.Group.Unbundled.Abs
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.GatewayGauss

/-- Orient both leaf pairs outwards and the central bridge from left to right.
    The four leaf loads and one hub load determine the five-edge cochain. -/
theorem tree_zero_boundary (bridge left₀ left₁ right₀ right₁ : ℝ)
    (hLeft₀ : -left₀ = 0) (hLeft₁ : -left₁ = 0)
    (hRight₀ : -right₀ = 0) (hRight₁ : -right₁ = 0)
    (hHub : bridge + left₀ + left₁ = 0) :
    bridge = 0 ∧ left₀ = 0 ∧ left₁ = 0 ∧ right₀ = 0 ∧ right₁ = 0 := by
  have hl₀ : left₀ = 0 := neg_eq_zero.mp hLeft₀
  have hl₁ : left₁ = 0 := neg_eq_zero.mp hLeft₁
  have hr₀ : right₀ = 0 := neg_eq_zero.mp hRight₀
  have hr₁ : right₁ = 0 := neg_eq_zero.mp hRight₁
  simp [hl₀, hl₁, hr₀, hr₁] at hHub ⊢
  exact hHub

/-- If a measured gateway ends on a source-free degree-three receiver, the
    two other oriented contacts together must cancel that reading. -/
theorem required_return (measured return₀ return₁ : ℝ)
    (hBalance : measured + return₀ + return₁ = 0) :
    |measured| / 2 ≤ max |return₀| |return₁| := by
  have hNeg : measured = -(return₀ + return₁) := by linarith
  have hSum : |measured| ≤ |return₀| + |return₁| := by
    rw [hNeg, abs_neg]
    exact abs_add_le _ _
  linarith [le_max_left |return₀| |return₁|, le_max_right |return₀| |return₁|]

end OPH.MamenasVisser.GatewayGauss
