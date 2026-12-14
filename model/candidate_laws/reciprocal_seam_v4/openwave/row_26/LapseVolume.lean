import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite radial shell comparison. The proper volume weights, positive radial
derivatives y = dr/dℓ, lapse readings, radial null inequality and exterior
vacuum calibration are hypotheses of the respective applications.
-/

namespace ReciprocalSeam.LapseVolume

variable {ι : Type*} [Fintype ι]

/-- No independent positive lower limit on the interior y is needed. -/
theorem survey_bound (w y N : ι → ℝ) (yR N₀ NR z : ℝ)
    (hw : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 1)
    (hy : ∀ i, 0 < y i) (rim : 0 < yR) (base : 0 < N₀)
    (floor : ∀ i, N₀ ≤ N i) (cap : NR ≤ z * N₀)
    (radial : ∀ i, N i / y i ≤ NR / yR) :
    0 < ∑ i, w i / y i ∧ (∑ i, w i / y i) ≤ z / yR := by
  constructor
  · obtain ⟨j, hj, hn⟩ := Finset.exists_ne_zero_of_sum_ne_zero
      (show (∑ i, w i) ≠ 0 by rw [norm]; exact one_ne_zero)
    exact Finset.sum_pos' (fun i _ => div_nonneg (hw i) (hy i).le)
      ⟨j, hj, div_pos (lt_of_le_of_ne (hw j) (Ne.symm hn)) (hy j)⟩
  calc
    _ ≤ ∑ i, w i * (z / yR) := by
      refine Finset.sum_le_sum fun i _ => ?_
      have point : 1 / y i ≤ z / yR := by
        apply le_of_mul_le_mul_left _ base
        rw [← mul_div_assoc, mul_one, ← mul_div_assoc, mul_comm N₀ z]
        exact (div_le_div_of_nonneg_right (floor i) (hy i).le).trans
          ((radial i).trans (div_le_div_of_nonneg_right cap rim.le))
      simpa only [← mul_div_assoc, mul_one] using mul_le_mul_of_nonneg_left point (hw i)
    _ = _ := by rw [← Finset.sum_mul, norm, one_mul]

/-- I can be the survey or any positive certified lower endpoint. -/
theorem compactness (I yR z : ℝ) (pos : 0 < I) (rim : 0 < yR)
    (survey : I ≤ z / yR) :
    1 - (z / I)^2 ≤ 1 - yR^2 := by
  have bound : yR ≤ z / I := by
    rw [le_div_iff₀ pos, mul_comm]
    exact (le_div_iff₀ rim).mp survey
  exact sub_le_sub_left (pow_le_pow_left₀ rim.le bound 2) 1

/-- For z = N(R)/N₀ and Q = N(2R)/N(R), only the product zQ
appears in the predicted comparison between the clock at 2R and N₀. -/
theorem exterior_clock (I yR z Q : ℝ) (pos : 0 < I) (rim : 0 < yR)
    (rise : 1 ≤ z) (survey : I * yR ≤ z)
    (vacuum : (2 * Q^2 - 1) * yR^2 = 1) :
    1 + I^2 ≤ 2 * (z * Q)^2 := by
  have h := pow_le_pow_left₀ (mul_pos pos rim).le survey 2
  have hz := pow_le_pow_left₀ (show (0 : ℝ) ≤ 1 by exact zero_le_one) rise 2
  apply le_of_mul_le_mul_right _ (pow_pos rim 2)
  linarith only [h, congrArg (fun a : ℝ => z^2 * a) vacuum,
    mul_le_mul_of_nonneg_right hz (sq_nonneg yR)]

assert_no_sorry survey_bound
assert_no_sorry compactness
assert_no_sorry exterior_clock

end ReciprocalSeam.LapseVolume
