import ObserverPatchHolography.EinsteinBranch.RecordMass
import Mathlib.Analysis.Complex.Trigonometric

/-! Two signed material momentum records, conditional on a Lorentz boost of the
same preparation. The central energy can be recovered without setting its
momentum to zero. The independent rest test is a separate hypothesis. -/

namespace ReciprocalSeam.OppositeBoosts

/-- Detector records in the frames of rapidities -η and +η, respectively.
`p` is the component parallel to their common calibrated axis. -/
noncomputable def records (c η E p zeroMinus zeroPlus : ℝ) : ℝ × ℝ :=
  (Real.cosh η * p + Real.sinh η * (E / c) + zeroMinus,
   Real.cosh η * p - Real.sinh η * (E / c) + zeroPlus)

def oddReading (r : ℝ × ℝ) : ℝ := r.1 - r.2

theorem momentum_difference (c η E p zm zp : ℝ) :
    oddReading (records c η E p zm zp) =
      2 * Real.sinh η * (E / c) + (zm - zp) := by
  unfold oddReading records
  ring

theorem infer_energy (c η E p z : ℝ) (hc : c ≠ 0) (hs : Real.sinh η ≠ 0) :
    c * oddReading (records c η E p z z) / (2 * Real.sinh η) = E := by
  rw [momentum_difference]
  field_simp
  ring

/-- Reassign two actual instruments to the opposite motions. Their two stable
zeros cancel even when they differ and their absolute values are unknown. -/
theorem swapped_instruments (c η E p a b : ℝ) :
    (oddReading (records c η E p a b) + oddReading (records c η E p b a)) / 2 =
      2 * Real.sinh η * (E / c) := by
  simp only [momentum_difference]
  ring

/-- A common zero may be different on each pair of frames. -/
theorem held_double_rapidity (c η E p z zHeld : ℝ) :
    oddReading (records c (2 * η) E p zHeld zHeld) =
      2 * Real.cosh η * oddReading (records c η E p z z) := by
  simp only [momentum_difference, sub_self, add_zero, Real.sinh_two_mul]
  ring

/-- Apply the same exchange of roles again at the withheld rapidity.
Stable zeros may even change between the two complete crossover rounds. -/
theorem held_double_crossover (c η E p a b aHeld bHeld : ℝ) :
    (oddReading (records c (2 * η) E p aHeld bHeld) +
      oddReading (records c (2 * η) E p bHeld aHeld)) / 2 =
      2 * Real.cosh η * ((oddReading (records c η E p a b) +
        oddReading (records c η E p b a)) / 2) := by
  rw [swapped_instruments, swapped_instruments, Real.sinh_two_mul]
  ring

/-- Without a differential-zero calibration any shift in energy can be
absorbed into the two pointers, preserving both individual readings. -/
theorem unmatched_zeros (c η E p zm zp shift : ℝ) :
    records c η (E + shift) p (zm - Real.sinh η * (shift / c))
      (zp + Real.sinh η * (shift / c)) = records c η E p zm zp := by
  unfold records
  congr 1 <;> ring

/-- The budget bounds the entire observed minus/plus error, including the
relative zero and the errors of both successive pointer readings. -/
theorem energy_error_bound (c s E observed budget : ℝ) (hc : 0 < c) (hs : 0 < s)
    (herr : |observed - 2 * s * (E / c)| ≤ budget) :
    |c * observed / (2 * s) - E| ≤ c * budget / (2 * s) := by
  have scaled : c * observed / (2 * s) - E =
      (c / (2 * s)) * (observed - 2 * s * (E / c)) := by
    field_simp
  rw [scaled, abs_mul, abs_of_pos (by positivity : 0 < c / (2 * s))]
  calc
    _ ≤ (c / (2 * s)) * budget := mul_le_mul_of_nonneg_left herr (by positivity)
    _ = _ := by ring

/-- An independent upper bound P on the *total* momentum gives a conservative
rest-energy interval on a positive timelike branch: E-cP ≤ R ≤ E. -/
theorem residual_motion (E R c p P : ℝ) (hE : 0 ≤ E) (hR : 0 ≤ R)
    (hc : 0 ≤ c) (hp : 0 ≤ p) (hP : p ≤ P)
    (shell : E ^ 2 = R ^ 2 + (c * p) ^ 2) : E - c * P ≤ R ∧ R ≤ E := by
  have hcp : 0 ≤ c * p := mul_nonneg hc hp
  have squareBound : E ^ 2 ≤ (R + c * p) ^ 2 := by nlinarith [mul_nonneg hR hcp]
  have leSum : E ≤ R + c * p := by nlinarith
  constructor
  · linarith [mul_le_mul_of_nonneg_left hP hc]
  · nlinarith [sq_nonneg (c * p)]

/-- Attach the named field/cap receipt to a settled charge and an energy
assignment. The receipt projection does not contain a material momentum
pointer. This remains an exact witness even when the receipt is the entire
raw field record, not just a pair of entropy readings. -/
theorem cap_receipt_counterexample {Caps : Type*} (cap : Caps) (E : ℝ) :
    let project := fun (reading : Caps × ℝ) => reading.1
    project (cap, E) = project (cap, E + 1) ∧ E ≠ E + 1 := by
  exact ⟨rfl, by linarith⟩

/-- The same two dictionaries on a sector of conserved load N. Closed work
is identical. Their predicted momentum differences, if actually measured,
differ by an explicit nonzero amount for c ≠ 0, sinh η ≠ 0. -/
theorem work_and_discriminant (initial final N E c η p z : ℝ) :
    (final + N) - (initial + N) = final - initial ∧
    oddReading (records c η (E + 1) p z z) -
      oddReading (records c η E p z z) = 2 * Real.sinh η / c := by
  constructor
  · ring
  · simp only [momentum_difference, sub_self, add_zero]
    ring

end ReciprocalSeam.OppositeBoosts
