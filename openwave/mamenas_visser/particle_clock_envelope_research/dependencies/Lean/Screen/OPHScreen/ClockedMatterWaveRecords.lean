import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace OPH.ClockedMatterWave

/-- The same nonzero sign contrast is compared with temporal and spatial neighbors.
The native stencil entails a relation between the two independently read phases. -/
theorem recurrence_to_cosines {center previousTime nextTime previousPlace nextPlace
    a b clockPhase placePhase : ℝ}
    (hCenter : center ≠ 0)
    (hTime : previousTime + nextTime = 2 * Real.cos clockPhase * center)
    (hPlace : previousPlace + nextPlace = 2 * Real.cos placePhase * center)
    (hNative : previousTime + nextTime =
      2 * Real.cos a * Real.cos b * center +
        Real.sin a * Real.sin b * (previousPlace + nextPlace)) :
    Real.cos clockPhase = Real.cos a * Real.cos b +
      Real.sin a * Real.sin b * Real.cos placePhase := by
  rw [hTime, hPlace] at hNative
  have h : (Real.cos clockPhase - (Real.cos a * Real.cos b +
      Real.sin a * Real.sin b * Real.cos placePhase)) * center = 0 := by
    nlinarith only [hNative]
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right hCenter)

private theorem half_sine_sq (x : ℝ) : Real.sin (x / 2) ^ 2 = (1 - Real.cos x) / 2 := by
  have h := Real.cos_two_mul_eq_one_sub (x / 2)
  rw [show 2 * (x / 2) = x by ring] at h
  linarith

/-- The square of the native temporal half-angle has the exact rest and
spatial contributions, with both angles in the observer's own units. -/
theorem lattice_phase_shell {a b clockPhase placePhase : ℝ}
    (h : Real.cos clockPhase = Real.cos a * Real.cos b +
      Real.sin a * Real.sin b * Real.cos placePhase) :
    Real.sin (clockPhase / 2) ^ 2 = Real.sin ((a - b) / 2) ^ 2 +
      Real.sin a * Real.sin b * Real.sin (placePhase / 2) ^ 2 := by
  rw [half_sine_sq, half_sine_sq, half_sine_sq, Real.cos_sub, h]
  ring

/-- Recounting distance and clock time in units of L native appointments
takes the quartic remainder to order L⁻², with physical velocity unchanged. -/
theorem rescale_quartic_shell {omega mass speedSquared k bound L : ℝ} (positive : 0 < L)
    (h : |omega ^ 2 - (mass ^ 2 + speedSquared * k ^ 2)| ≤ bound * k ^ 4) :
    |(L * omega) ^ 2 - ((L * mass) ^ 2 + speedSquared * (L * k) ^ 2)| ≤
      (bound / L ^ 2) * (L * k) ^ 4 := by
  rw [show (L * omega) ^ 2 - ((L * mass) ^ 2 + speedSquared * (L * k) ^ 2) =
      L ^ 2 * (omega ^ 2 - (mass ^ 2 + speedSquared * k ^ 2)) by ring,
    abs_mul, abs_of_nonneg (sq_nonneg L)]
  calc
    L ^ 2 * |omega ^ 2 - (mass ^ 2 + speedSquared * k ^ 2)| ≤
        L ^ 2 * (bound * k ^ 4) := mul_le_mul_of_nonneg_left h (sq_nonneg L)
    _ = (bound / L ^ 2) * (L * k) ^ 4 := by
      field_simp [ne_of_gt positive]

/-- Intermediate coefficients from a separately timed apparatus transfer to a
reference shell with the calibration errors and the measured wave number. -/
theorem transfer_shell {omega massSq speedSq referenceMassSq referenceSpeedSq k
    remainder massError speedError : ℝ}
    (hWave : |omega ^ 2 - (massSq + speedSq * k ^ 2)| ≤ remainder)
    (hMass : |massSq - referenceMassSq| ≤ massError)
    (hSpeed : |speedSq - referenceSpeedSq| ≤ speedError) :
    |omega ^ 2 - (referenceMassSq + referenceSpeedSq * k ^ 2)| ≤
      remainder + massError + speedError * k ^ 2 := by
  have hVelocity : |(speedSq - referenceSpeedSq) * k ^ 2| ≤ speedError * k ^ 2 := by
    rw [abs_mul, abs_of_nonneg (sq_nonneg k)]
    exact mul_le_mul_of_nonneg_right hSpeed (sq_nonneg k)
  rw [show omega ^ 2 - (referenceMassSq + referenceSpeedSq * k ^ 2) =
    (omega ^ 2 - (massSq + speedSq * k ^ 2) + (massSq - referenceMassSq)) +
      (speedSq - referenceSpeedSq) * k ^ 2 by ring]
  calc
    _ ≤ |omega ^ 2 - (massSq + speedSq * k ^ 2) + (massSq - referenceMassSq)| +
        |(speedSq - referenceSpeedSq) * k ^ 2| := abs_add_le _ _
    _ ≤ _ := add_le_add ((abs_add_le _ _).trans (add_le_add hWave hMass)) hVelocity

end OPH.ClockedMatterWave
