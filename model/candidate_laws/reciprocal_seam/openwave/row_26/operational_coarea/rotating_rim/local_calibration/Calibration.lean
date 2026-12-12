import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Conditional conversion for one resolved optical cell.
A is optical area, p the regular pilot area, m the measured kinetic weight,
n the proposed lapse and l the optical depth in pilot units.
The finite-element and clock identifications are hypotheses.
-/

namespace ReciprocalSeam.LocalCalibration

set_option autoImplicit false

/-- A scalar on a two-dimensional spatial sheet fixes a lapse, hence an area. -/
theorem sheet (A p m n : ℝ) (hA : 0 < A) (row : A * n = p * m) :
    n = p * m / A ∧ A * n ^ 2 = (p * m) ^ 2 / A := by
  constructor
  · exact (eq_div_iff hA.ne').2 (by nlinarith)
  · apply (eq_div_iff hA.ne').2
    rw [← row]
    ring

/-- If one lapse covers a single and a joined cell, their measured optical
areas must have ratio two on either scalar identification. -/
theorem common (S D k p : ℝ) (hk : k ≠ 0)
    (one : S * k = p) (two : D * k = p * 2) : D = 2 * S := by
  apply mul_right_cancel₀ hk
  linarith

/-- With independently common optical depth, the three-dimensional scalar
kinetic weight determines the proper *tangential* area. -/
theorem layer (A p m n l : ℝ) (hl : 0 < l)
    (row : A * n ^ 2 * l = p * m) :
    A * n ^ 2 = p * m / l :=
  (eq_div_iff hl.ne').2 row

/-- If optical depth is free, the same kinetic weight permits any positive
lapse. The optical area is held fixed. -/
theorem free_depth (A p m n : ℝ)
    (hA : 0 < A) (hp : 0 < p) (hm : 0 < m) (hn : 0 < n) :
    ∃ l : ℝ, 0 < l ∧ A * n ^ 2 * l = p * m := by
  have hd := mul_pos hA (pow_pos hn 2)
  refine ⟨p * m / (A * n ^ 2), div_pos (mul_pos hp hm) hd, ?_⟩
  field_simp

/-- Two cells, one orientation of clock ratios. In the sheet interpretation
the ratio is r, in the common-depth interpretation its square is r. -/
theorem clock_discriminator (S D p n m : ℝ) (hD : 0 < D) (hn : 0 < n)
    (one : S * n = p) (two : D * m = p * 2) :
    m / n = 2 * S / D := by
  apply (div_eq_div_iff hn.ne' hD.ne').2
  nlinarith

end ReciprocalSeam.LocalCalibration

open ReciprocalSeam.LocalCalibration

assert_no_sorry sheet
assert_no_sorry common
assert_no_sorry layer
assert_no_sorry free_depth
assert_no_sorry clock_discriminator
