import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset

namespace LevelIndexedRepair.GuideRecoil

/-- Compare the two guide contrasts and their difference in one Cartesian component. -/
theorem recoil_spread_component (a b x y L S : ℝ) (long : L = a*x-b*y)
    (short : S = (a+b)*x + a*y) :
    2 * (L^2 + S^2 + (L-S)^2) =
      (a^2 + b^2 + (a+b)^2) * (x^2 + y^2 + (x+y)^2) := by
  rw [long, short]
  ring

/-- Lengths may be taken in independently oriented frames with calibrated Euclidean units. -/
theorem recoil_spread {n : ℕ} (a b : ℝ) (x y L S : Fin n → ℝ)
    (long : ∀ i, L i = a*x i - b*y i)
    (short : ∀ i, S i = (a+b)*x i + a*y i) :
    2 * (∑ i, (L i^2 + S i^2 + (L i-S i)^2)) =
      (a^2+b^2+(a+b)^2) * (∑ i, (x i^2+y i^2+(x i+y i)^2)) := by
  simp only [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ =>
    recoil_spread_component a b (x i) (y i) (L i) (S i) (long i) (short i)

/-- Sort three masses. The middle member is a distance a from one end, b from the other. -/
theorem mass_diameter_bounds (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    3*(a+b)^2 ≤ 2*(a^2+b^2+(a+b)^2) ∧
    a^2+b^2+(a+b)^2 ≤ 2*(a+b)^2 := by
  constructor
  · nlinarith [sq_nonneg (a-b)]
  · nlinarith [mul_nonneg ha hb]

end LevelIndexedRepair.GuideRecoil
