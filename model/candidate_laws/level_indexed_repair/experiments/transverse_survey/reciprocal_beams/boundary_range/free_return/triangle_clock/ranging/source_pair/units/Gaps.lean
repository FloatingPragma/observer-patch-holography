import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.ReceiptGapArea

/-- Both areas include the common positive entropy-per-area coefficient.
The eight-pair entropy requirement implies an odd-group area floor even
when every even area is left as a distinct unknown variable. -/
theorem odd_total (odd even : Fin 8 → ℝ) (nonneg : ∀ i, 0 ≤ even i)
    (contrast : (∑ i, odd i) - (∑ i, even i) = 4 * Real.log 3) :
    4 * Real.log 3 ≤ ∑ i, odd i := by
  have h : 0 ≤ ∑ i, even i := Finset.sum_nonneg (fun i _ => nonneg i)
  linarith

/-- duration2 i = eta * c² * (the actual proper duration of one named local
inter-receipt interval)². Each recorded interval contains a full triangle
tour, giving the isoperimetric cap for that one experiment. -/
theorem rms_floor (area duration2 : Fin 8 → ℝ)
    (target : 4*Real.log 3 ≤ ∑ i, area i)
    (cap : ∀ i, 12*Real.sqrt 3*area i ≤ duration2 i) :
    6*Real.sqrt 3*Real.log 3 ≤ (∑ i, duration2 i)/8 := by
  have hc := Finset.sum_le_sum (s := (Finset.univ : Finset (Fin 8))) (fun i _ => cap i)
  rw [← Finset.mul_sum] at hc
  have h := mul_le_mul_of_nonneg_left target (by positivity : 0 ≤ 12*Real.sqrt 3)
  linarith only [hc,h]

/-- The six-readings-only comparison concentrates the entire signed area
requirement on one odd/even pair. -/
theorem exceptional_gap (odd duration2 : ℝ)
    (target : 4*Real.log 3 ≤ odd) (cap : 12*Real.sqrt 3*odd ≤ duration2) :
    48*Real.sqrt 3*Real.log 3 ≤ duration2 := by
  have h := mul_le_mul_of_nonneg_left target (by positivity : 0 ≤ 12*Real.sqrt 3)
  linarith only [h, cap]

end OPH.ReceiptGapArea
