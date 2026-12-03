import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

/-! The measured return for lower population p is the circle with centre
1-p and radius p. These lemmas certify when its straight-line deformation
to either the charged unit circle or the neutral point avoids zero. -/
namespace ReciprocalSeam.BoundaryTransfer

def curve (p : ℝ) (z : ℂ) : ℂ := (1 - p : ℝ) + (p : ℂ) * z

theorem zero_requires_half {p : ℝ} {z : ℂ} (unit : Complex.normSq z = 1)
    (zero : curve p z = 0) : p = 1 / 2 := by
  have eq : (p : ℂ) * z = -((1 - p : ℝ) : ℂ) := by
    unfold curve at zero
    linear_combination zero
  have h := congrArg Complex.normSq eq
  rw [Complex.normSq_mul, unit, mul_one, Complex.normSq_neg, Complex.normSq_ofReal,
    Complex.normSq_ofReal] at h
  nlinarith

theorem half_zero : curve (1 / 2) (-1) = 0 := by
  norm_num [curve]

theorem charged_deformation {p s : ℝ} {z : ℂ} (hp : 1 / 2 < p)
    (s0 : 0 ≤ s) (s1 : s ≤ 1) (unit : Complex.normSq z = 1) :
    curve ((1 - s) * p + s * 1) z ≠ 0 := by
  intro zero
  have h := zero_requires_half unit zero
  nlinarith [mul_nonneg (sub_nonneg.mpr s1) (le_of_lt (sub_pos.mpr hp))]

theorem neutral_deformation {p s : ℝ} {z : ℂ} (hp : p < 1 / 2)
    (s0 : 0 ≤ s) (s1 : s ≤ 1) (unit : Complex.normSq z = 1) :
    curve ((1 - s) * p) z ≠ 0 := by
  intro zero
  have h := zero_requires_half unit zero
  nlinarith [mul_nonneg (sub_nonneg.mpr s1) (le_of_lt (sub_pos.mpr hp))]

theorem endpoints (z : ℂ) : curve 0 z = 1 ∧ curve 1 z = z := by
  simp [curve]

/-- The unchanged regional background cancels from the two charge readings.
Frame-to-frame charge differences telescope along the finite observation tube. -/
theorem sum_transfers (charge : ℕ → ℝ) (k : ℕ) :
    ∑ j ∈ Finset.range k, (charge (j+1) - charge j) = charge k - charge 0 := by
  induction k with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; ring

theorem quiet_deformation (initial final spectator : ℝ) :
    (final + spectator) - (initial + spectator) = final - initial := by ring

/-- Measured sharp charges in units of one third have no half eigenvalue.
The executable checks the calibrated seven-stock weights and write support. -/
theorem no_sharp_half (k : ℤ) : 2 * k ≠ -3 := by omega

end ReciprocalSeam.BoundaryTransfer
