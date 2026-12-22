import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.HeldRecoil

/-- A standing reading and a first moving reading predict the second
moving reading at twice the momentum, independent of the momentum scale. -/
theorem twice_momentum_held_energy {e₀ e₁ e₂ p : ℝ}
    (first : e₁ ^ 2 = e₀ ^ 2 + p ^ 2)
    (second : e₂ ^ 2 = e₀ ^ 2 + (2 * p) ^ 2) :
    e₂ ^ 2 = 4 * e₁ ^ 2 - 3 * e₀ ^ 2 := by
  rw [first, second]
  ring

/-- On one positive mass shell, doubling a physical momentum strictly
more than doubles its kinetic energy and strictly less than quadruples it. -/
theorem doubled_momentum_bounds {m p g₁ g₂ : ℝ}
    (hm : 0 < m) (h₁ : 0 < g₁) (h₂ : 0 < g₂)
    (first : g₁ ^ 2 + 2 * m * g₁ = p ^ 2)
    (second : g₂ ^ 2 + 2 * m * g₂ = (2 * p) ^ 2) :
    2 * g₁ < g₂ ∧ g₂ < 4 * g₁ := by
  constructor
  · by_contra! h
    have hsum : 0 ≤ 2 * g₁ + g₂ := by positivity
    have hsquare := mul_nonneg (sub_nonneg.mpr h) hsum
    have hlinear := mul_nonneg (show 0 ≤ 2 * m by positivity) (sub_nonneg.mpr h)
    nlinarith [mul_pos hm h₁]
  · by_contra! h
    have hsum : 0 ≤ g₂ + 4 * g₁ := by positivity
    have hsquare := mul_nonneg (sub_nonneg.mpr h) hsum
    have hlinear := mul_nonneg (show 0 ≤ 2 * m by positivity) (sub_nonneg.mpr h)
    nlinarith [sq_pos_of_pos h₁]

end OPH.MamenasVisser.HeldRecoil
