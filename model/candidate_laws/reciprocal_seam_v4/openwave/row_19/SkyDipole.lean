import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two epochs of the signed angular comparison. The geometric hypotheses
are explicit bin weights on the supplied direction menu. This theorem
concerns the measured dipole. It does not assume a gravitational field. -/
namespace ReciprocalSeam.SkyDipole

variable {ι : Type*} {s : Finset ι} {W P b : ι → ℝ} {m w : ℝ}

/-- P is the calibrated clock label times the measured power in a bin.
b is the independently integrated first angular moment for that bin.
The geometric calibration factors have been included in b. -/
theorem bins (full : ∀ i ∈ s, P i ≠ 0 → w^2*b i = m-W i) :
    w^2*(∑ i ∈ s, b i*P i) =
      m*(∑ i ∈ s, P i) - ∑ i ∈ s, W i * P i := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  by_cases p : P i = 0
  · simp [p]
  · rw [← mul_assoc, full i hi p, sub_mul]

/-- Exterior cancellation needs only the occupied bins. -/
theorem exterior (cancel : ∀ i ∈ s, P i ≠ 0 → b i = 0) :
    ∑ i ∈ s, b i*P i = 0 := by
  apply Finset.sum_eq_zero
  intro i hi
  by_cases p : P i = 0
  · rw [p, mul_zero]
  · rw [cancel i hi p, zero_mul]

/-- At two marks the entire common offset drops out. The two readings
recover both independently calibrated clock moments. -/
theorem twoMarks {x y a b E P : ℝ}
    (elapsed : y ≠ x) (first : w^2*a = x*E-P) (last : w^2*b = y*E-P) :
    w^2*((b-a)/(y-x)) = E ∧ w^2*(x*((b-a)/(y-x))-a) = P := by
  have weight : w^2*((b-a)/(y-x)) = E := by
    rw [← mul_div_assoc, div_eq_iff (sub_ne_zero.mpr elapsed)]
    linarith only [first, last]
  refine ⟨weight, ?_⟩
  rw [mul_sub, mul_left_comm, weight, first]
  ring

/-- Inside one empty band doubling the surveyed radius quarters the dipole slope. -/
theorem doubleRadius {g h E : ℝ} (hw : 0 < w)
    (inner : w^2*g = E) (outer : (2*w)^2*h = E) :
    4*h = g := by
  apply mul_left_cancel₀ (pow_ne_zero 2 hw.ne')
  linarith only [inner, outer]

assert_no_sorry bins
assert_no_sorry exterior
assert_no_sorry twoMarks
assert_no_sorry doubleRadius
end ReciprocalSeam.SkyDipole
