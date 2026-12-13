import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/- Scalar part of the neutral-cut argument in BREAKUP.md. The contact
   expansion, commutator estimate and fragment certificates are separate. -/

namespace ReciprocalSeam.FreeRecords

noncomputable def gain (a b : ℝ) : ℝ :=
  ((2 - a - b) * 360^2 - (a + b) * 360) / 15616860

theorem chargedEnd (a b : ℝ)
    (charged : a ≤ 170 * (1 - a) + 1/1000) (other : b ≤ 1) :
    25/10000000 < gain a b := by
  unfold gain
  linarith

theorem belowSplit (g a b left right joined floorL floorR : ℝ)
    (rate : 78/100 ≤ g)
    (charged : a ≤ 170 * (1 - a) + 1/1000) (other : b ≤ 1)
    (trialL : left ≤ floorL + 1/10000000)
    (trialR : right ≤ floorR + 1/10000000)
    (trial : joined = left + right - g * gain a b) :
    joined + 17/10000000 < floorL + floorR := by
  have h := chargedEnd a b charged other
  have pos : 0 ≤ gain a b := by linarith
  have hprod := mul_le_mul_of_nonneg_right rate pos
  linarith

theorem neutralControl : gain 1 1 < 0 := by
  norm_num [gain]

theorem jointReading (p t base price loss : ℝ)
    (positive : 0 < t)
    (partition : base + t * (1 - p) ≤ price + loss) :
    (base + t - price - loss) / t ≤ p := by
  apply (div_le_iff₀ positive).mpr
  linarith

end ReciprocalSeam.FreeRecords
