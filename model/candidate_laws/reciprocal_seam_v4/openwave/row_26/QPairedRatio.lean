import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional comparison of two sites on two groups of closure words.
The clock transfer, optical calibration and fixed-volume slopes are inputs. -/
namespace ReciprocalSeam.QPairedRatio

/-- X can be AC, BD and Y can be AD, BC. Cross-multiply before summing.
Each word's weight applies at both sites. No equality between words is needed. -/
theorem weighted_cross {X Y : Type*} [Fintype X] [Fintype Y]
    (w q b : X → ℝ) (v r d : Y → ℝ) (C : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hv : ∀ j, 0 ≤ v j)
    (cross : ∀ i j, b i * r j ≤ C^2 * (q i * d j)) :
    (∑ i, w i * b i) * (∑ j, v j * r j) ≤
      C^2 * ((∑ i, w i * q i) * (∑ j, v j * d j)) := by
  simp only [Finset.sum_mul]
  simp only [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  apply Finset.sum_le_sum
  intro j _
  linarith only [mul_le_mul_of_nonneg_left (cross i j) (mul_nonneg (hw i) (hv j))]

/-- Here t,u are positive fractional shifts about the two reference areas.
The bound is tight at equal shifts. -/
theorem harmonic_bound {t u C : ℝ} (ht : 0 < t) (hu : 0 < u)
    (ht' : t < 1) (hu' : u < 1) (hc : 0 < C)
    (cap : (1+t)*(1+u) ≤ C^2 * (1-t)*(1-u)) :
    1 < C ∧ (t+u)/2 ≤ (C-1)/(C+1) := by
  have hsq : 0 < C^2 - 1 := by
    by_contra! hn
    linarith only [ht, hu, cap, mul_nonpos_of_nonpos_of_nonneg hn
      (mul_nonneg (sub_nonneg.mpr ht'.le) (sub_nonneg.mpr hu'.le))]
  have one : 1 < C := by
    by_contra! hn
    linarith only [hsq, mul_nonneg (sub_nonneg.mpr hn) (show 0 ≤ 1+C by linarith)]
  refine ⟨one, (le_div_iff₀ (show 0 < C+1 by linarith)).mpr ?_⟩
  have h : (2+t+u)^2 ≤ (C*(2-t-u))^2 := by
    linarith only [cap, mul_nonneg hsq.le (sq_nonneg (t-u))]
  by_contra! hn
  have pos : 0 < C*(2-t-u) := mul_pos hc (by linarith)
  linarith only [h, mul_pos (show 0 < 2+t+u-C*(2-t-u) by linarith)
    (show 0 < 2+t+u+C*(2-t-u) by linarith)]

assert_no_sorry weighted_cross
assert_no_sorry harmonic_bound
end ReciprocalSeam.QPairedRatio
