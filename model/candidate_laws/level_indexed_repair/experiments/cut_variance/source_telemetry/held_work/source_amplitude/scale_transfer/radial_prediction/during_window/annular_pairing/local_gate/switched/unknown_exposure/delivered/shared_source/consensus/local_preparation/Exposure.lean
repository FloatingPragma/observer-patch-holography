import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace OPH.LocalSource

/-- k = n + 4. Each scheduled sweep contains all sixteen original preparations.
The two changes preserve the two total packet counts exactly. -/
theorem matched_dose (n : ℕ) :
    4 * (n + 7) + 12 * (n + 3) = 16 * (n + 4) ∧
    4 * (n + 1) + 12 * (n + 5) = 16 * (n + 4) ∧
    16 * (n + 4) + 48 = 16 * (n + 7) := by
  constructor
  · ring
  constructor <;> ring

/-- The centered finite contrast measures the difference between the two
stratum means, in every such experiment with positive k. -/
theorem centered_reading (k rare ordinary : ℝ) (hk : k ≠ 0) :
    ((4 * (k + 3) * rare + 12 * (k - 1) * ordinary) / (16 * k) -
     (4 * (k - 3) * rare + 12 * (k + 1) * ordinary) / (16 * k)) /
      (3 / (2 * k)) = rare - ordinary := by
  field_simp [hk] <;> ring

open Filter
open scoped Topology

/-- A differentiable extension and upper bounds on just two sequences of
physically realized preparations force the derivative at saturation. -/
theorem attained_stationarity (F : ℝ → ℝ) (d : ℝ) (hu : HasDerivAt F d 0)
    (right left : ℕ → ℝ)
    (hr : Tendsto right atTop (𝓝[>] 0)) (hl : Tendsto left atTop (𝓝[<] 0))
    (pos : ∀ n, 0 < right n) (neg : ∀ n, left n < 0)
    (br : ∀ n, F (right n) ≤ F 0) (bl : ∀ n, F (left n) ≤ F 0) :
    d = 0 := by
  have lims := hasDerivAt_iff_tendsto_slope_left_right.mp hu
  apply le_antisymm
  · apply le_of_tendsto' (lims.2.comp hr)
    intro n
    simp only [Function.comp_apply, slope_def_field, sub_zero]
    exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (br n)) (pos n).le
  · apply ge_of_tendsto' (lims.1.comp hl)
    intro n
    simp only [Function.comp_apply, slope_def_field, sub_zero]
    exact div_nonneg_of_nonpos (sub_nonpos.mpr (bl n)) (neg n).le

end OPH.LocalSource
