import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Observable calibration and identifiability on a finite native source.
The numerical protocol identifies the clock and image linear forms separately.
A common reconstruction of those records is distinct from identifying their
proper metric, action stress or Newton coupling. -/

namespace OPH.EinsteinBranch.NativeCommonGeometry

variable {E F : Type*} [AddCommGroup E] [Module ℝ E]
  [AddCommGroup F] [Module ℝ F]

/-- An independently calibrated left inverse of the clock record map predicts
any separately identified linear source observable. -/
theorem forecast_of_clock_inverse (clock : E →ₗ[ℝ] F) (inverse : F →ₗ[ℝ] E)
    (observable : E →ₗ[ℝ] ℝ) (h : ∀ x, inverse (clock x) = x) (x : E) :
    observable (inverse (clock x)) = observable x := by
  rw [h x]

/-- No function of incomplete clock records can recover an observable which
changes on an invisible source direction. -/
theorem no_forecast_on_hidden_direction (clock : E →ₗ[ℝ] F)
    (observable : E →ₗ[ℝ] ℝ) (d : E) (hidden : clock d = 0)
    (visible : observable d ≠ 0) :
    ¬ ∃ decoder : F → ℝ, ∀ x, decoder (clock x) = observable x := by
  rintro ⟨decoder, agreement⟩
  have hzero : decoder 0 = 0 := by simpa using agreement 0
  have hd := agreement d
  rw [hidden, hzero] at hd
  exact visible hd.symm

/-- Recorded source contrasts add on the same affine preparation family. -/
theorem hidden_pair_records (clock : E →ₗ[ℝ] F) (d x : E)
    (hidden : clock d = 0) : clock (x + d) = clock x := by
  rw [map_add, hidden, add_zero]

/-- A finite linear score carries the full error from every retained time bin. -/
theorem score_error_bound {ι : Type*} [Fintype ι]
    (w noise error : ι → ℝ) (h : ∀ i, |noise i| ≤ error i) :
    |∑ i, w i * noise i| ≤ ∑ i, |w i| * error i := by
  calc
    _ ≤ ∑ i, |w i * noise i| := Finset.abs_sum_le_sum_abs _ _
    _ = ∑ i, |w i| * |noise i| := by simp only [abs_mul]
    _ ≤ ∑ i, |w i| * error i := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (h i) (abs_nonneg _)

/-- A common scalar response calibrated on ordinary matter predicts the
second source comparison up to its separately established residuals. -/
theorem ordinary_calibration_transfer_bound
    (ordinaryStress overlapStress ordinaryRead overlapRead gain error₀ error₁ : ℝ)
    (h₀ : |ordinaryRead - gain * ordinaryStress| ≤ error₀)
    (h₁ : |overlapRead - gain * overlapStress| ≤ error₁) :
    |overlapRead * ordinaryStress - ordinaryRead * overlapStress| ≤
      |ordinaryStress| * error₁ + |overlapStress| * error₀ := by
  have identity : overlapRead * ordinaryStress - ordinaryRead * overlapStress =
      ordinaryStress * (overlapRead - gain * overlapStress) -
      overlapStress * (ordinaryRead - gain * ordinaryStress) := by ring
  rw [identity]
  calc
    _ ≤ |ordinaryStress * (overlapRead - gain * overlapStress)| +
        |overlapStress * (ordinaryRead - gain * ordinaryStress)| := abs_sub _ _
    _ = |ordinaryStress| * |overlapRead - gain * overlapStress| +
        |overlapStress| * |ordinaryRead - gain * ordinaryStress| := by
      simp only [abs_mul]
    _ ≤ |ordinaryStress| * error₁ + |overlapStress| * error₀ :=
      add_le_add (mul_le_mul_of_nonneg_left h₁ (abs_nonneg _))
        (mul_le_mul_of_nonneg_left h₀ (abs_nonneg _))

assert_no_sorry forecast_of_clock_inverse
assert_no_sorry no_forecast_on_hidden_direction
assert_no_sorry hidden_pair_records
assert_no_sorry score_error_bound
assert_no_sorry ordinary_calibration_transfer_bound
#print axioms forecast_of_clock_inverse
#print axioms no_forecast_on_hidden_direction
#print axioms hidden_pair_records
#print axioms score_error_bound
#print axioms ordinary_calibration_transfer_bound

end OPH.EinsteinBranch.NativeCommonGeometry
