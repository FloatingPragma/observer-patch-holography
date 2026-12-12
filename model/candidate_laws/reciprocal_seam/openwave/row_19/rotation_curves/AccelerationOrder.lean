import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Order tests for the reconstructed radial acceleration of one galaxy.
A common positive multiplier of the ordinate or abscissa can be absorbed
into F. An application to gas requires the circular tracer interpretation. -/

namespace AccelerationOrder

/-- The lower and upper data bounds force the order of the baryon inputs. -/
theorem forced {F : ℝ → ℝ} (hf : Monotone F) {x y l u : ℝ}
    (hl : l ≤ F x) (hu : F y ≤ u) (h : u < l) : y < x := by
  exact lt_of_not_ge fun hxy ↦ (not_lt_of_ge (hl.trans ((hf hxy).trans hu))) h

/-- A decreasing total-to-baryon ratio also bounds the minimum input separation. -/
theorem ratio_bound {F : ℝ → ℝ} (hf : Monotone F)
    (gain : ∀ a b, 0 < a → a ≤ b → F b * a ≤ F a * b)
    {x y l u : ℝ} (hy : 0 < y) (hl : l ≤ F x) (hu : F y ≤ u) (h : u < l) :
    l * y ≤ u * x := by
  have hxy := forced hf hl hu h
  exact (mul_le_mul_of_nonneg_right hl hy.le).trans
    ((gain y x hy hxy.le).trans (mul_le_mul_of_nonneg_right hu (hy.trans hxy).le))

/-- ESO 563-G021, already granting five errors and another 23.17 km/s at
each ring. Only the disk contributes to these two catalogue templates. -/
theorem eso563 (F : ℝ → ℝ) (hf : Monotone F) (d : ℝ) (hd : 0 ≤ d)
    (outer : (283 - 5 * 2.96 - 23.17)^2 / 8.47 ≤ F (d * 241.76^2 / 8.47))
    (inner : F (d * 137.48^2 / 2.23) ≤ (74.1 + 5 * 5.69 + 23.17)^2 / 2.23) :
    False := by
  have h := forced hf outer inner (by norm_num)
  norm_num at h
  linarith only [hd,h]

/-- IC 4202. Two separated pairs at five errors plus 10 km/s.
The two forced orders contradict one another for every nonnegative
gas, disk and bulge weight, including a vanishing component. -/
theorem ic4202 (F : ℝ → ℝ) (hf : Monotone F)
    (g d b : ℝ) (hg : 0 ≤ g) (hd : 0 ≤ d)
    (lo₁ : (156 - 5 * 3.16 - 10)^2 / 3.13 ≤
      F ((g * 0.9^2 + d * 74.68^2 + b * 172.53^2) / 3.13))
    (hi₁ : F ((g * 44.73^2 + d * 205.55^2 + b * 101.13^2) / 15.75) ≤
      (248 + 5 * 5.08 + 10)^2 / 15.75)
    (lo₂ : (192 - 5 * 3.14 - 10)^2 / 3.95 ≤
      F ((d * 91.45^2 + b * 173.49^2) / 3.95))
    (hi₂ : F ((g * 2.22^2 + d * 20.98^2 + b * 133.76^2) / 0.77) ≤
      (35.1 + 5 * 3.96 + 10)^2 / 0.77) :
    False := by
  have h₁ := forced hf lo₁ hi₁ (by norm_num)
  have h₂ := forced hf lo₂ hi₂ (by norm_num)
  norm_num at h₁ h₂
  linarith only [hg,hd,h₁,h₂]

end AccelerationOrder

assert_no_sorry AccelerationOrder.ratio_bound
assert_no_sorry AccelerationOrder.eso563
assert_no_sorry AccelerationOrder.ic4202
