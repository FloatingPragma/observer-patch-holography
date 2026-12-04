import ObserverPatchHolography.EinsteinBranch.ObservedSphere

namespace OPH.ReciprocalSeam.LevelScaling

open OPH.EinsteinBranch.ObservedSphere

private theorem cells_as_square (l : ℕ) :
    (cells l : ℝ) = 20 * ((2 : ℝ) ^ l) ^ 2 := by
  have four_pow : (4 : ℝ) ^ l = ((2 : ℝ) ^ l) ^ 2 := by
    rw [← pow_mul, mul_comm l, pow_mul]
    norm_num
  simp [cells, four_pow]

/-- The dimensionless rate remains testable with a different independently
calibrated physical cell area at each level. The whole-screen attachment
and four-dimensional de Sitter rate have to hold for that level. -/
theorem normalized_rate_sq {l : ℕ} {grain horizonArea H c : ℝ}
    (screen : horizonArea = (cells l : ℝ) * grain)
    (vacuum : H ^ 2 * horizonArea = 4 * Real.pi * c ^ 2) :
    ((2 : ℝ) ^ l * H) ^ 2 * grain = Real.pi * c ^ 2 / 5 := by
  rw [screen, cells_as_square] at vacuum
  calc
    _ = (H ^ 2 * (20 * ((2 : ℝ) ^ l) ^ 2 * grain)) / 20 := by ring
    _ = _ := by rw [vacuum]; ring

/-- If the two levels share the physical area per cell and light-speed
calibration, rates on the expanding vacuum branch differ by exactly
(2 ^ k). There is no measured level-to-level attachment in this premise. -/
theorem positive_rate_transfer {l k : ℕ} {grain A B H J c : ℝ}
    (hGrain : 0 < grain) (hH : 0 ≤ H) (hJ : 0 ≤ J)
    (first : A = (cells l : ℝ) * grain)
    (next : B = (cells (l + k) : ℝ) * grain)
    (firstVacuum : H ^ 2 * A = 4 * Real.pi * c ^ 2)
    (nextVacuum : J ^ 2 * B = 4 * Real.pi * c ^ 2) :
    H = (2 : ℝ) ^ k * J := by
  have hSq : ((2 : ℝ) ^ l * H) ^ 2 = ((2 : ℝ) ^ (l + k) * J) ^ 2 :=
    mul_right_cancel₀ hGrain.ne'
      ((normalized_rate_sq first firstVacuum).trans (normalized_rate_sq next nextVacuum).symm)
  have hNonnegX : 0 ≤ (2 : ℝ) ^ l * H := by positivity
  have hNonnegY : 0 ≤ (2 : ℝ) ^ (l + k) * J := by positivity
  have hScaled : (2 : ℝ) ^ l * H = (2 : ℝ) ^ (l + k) * J :=
    le_antisymm
      (le_of_sq_le_sq hSq.le hNonnegY)
      (le_of_sq_le_sq hSq.symm.le hNonnegX)
  rw [pow_add, mul_assoc] at hScaled
  exact mul_left_cancel₀ (by positivity : (2 : ℝ) ^ l ≠ 0) hScaled

/-- The waist ratio cancels a level-specific common positive area scale.
The argument is the product of the local vacuum rate and proper duration. -/
noncomputable def waistRatio (rate duration : ℝ) : ℝ :=
  4 / (1 + Real.tanh (rate * duration / 2) ^ 2) ^ 2

/-- Independently surveyed positive round waists realize the ratio on the
static de Sitter branch. The same formula applies if all areas are read
in an arbitrary common positive unit. -/
theorem waist_ratio_of_readings {A first second rate duration : ℝ}
    (hA : 0 < A) (hFirst : 0 < first)
    (readFirst : first = A * Real.tanh (rate * duration / 2) ^ 2)
    (readSecond : second = A * Real.tanh (2 * (rate * duration / 2)) ^ 2) :
    second / first = waistRatio rate duration := by
  have doubled := deSitter_diamond_double_duration hA readFirst readSecond
  have fraction : first / A = Real.tanh (rate * duration / 2) ^ 2 := by
    rw [readFirst, mul_div_cancel_left₀ _ hA.ne']
  rw [fraction] at doubled
  unfold waistRatio
  have hDen : (1 + Real.tanh (rate * duration / 2) ^ 2) ^ 2 ≠ 0 := by positivity
  apply (div_eq_div_iff hFirst.ne' hDen).mpr
  exact doubled

/-- Area ratios at matched proper baselines agree without an SI second or
an absolute area unit. A flat insensitive readout must be ruled out
independently. -/
theorem waist_ratio_transfer {k : ℕ} {H J T : ℝ}
    (hRates : H = (2 : ℝ) ^ k * J) :
    waistRatio H T = waistRatio J ((2 : ℝ) ^ k * T) := by
  have hTime : H * T = J * ((2 : ℝ) ^ k * T) := by rw [hRates]; ring
  unfold waistRatio
  rw [hTime]

assert_no_sorry normalized_rate_sq
assert_no_sorry positive_rate_transfer
assert_no_sorry waist_ratio_of_readings
assert_no_sorry waist_ratio_transfer

end OPH.ReciprocalSeam.LevelScaling
