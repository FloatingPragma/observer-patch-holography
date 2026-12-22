import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Interchanging a transit and a local comparison

The same preparation P and readout O must apply to both orders.
The scale c multiplies the whole comparison R. These statements
are conditional on that factorization of the measured tables.
-/

namespace OPH.Duet.Transit

variable {n : ℕ} (O T R P : Matrix (Fin n) (Fin n) ℂ) (c : ℂ)

/-- The determinant comparison survives noncommuting and singular maps. -/
theorem scale :
    (O * (c • R) * T * P).det = c^n * (O * T * R * P).det := by
  simp only [Matrix.det_mul, Matrix.det_smul, Fintype.card_fin]
  ring

/-- Only the denominator table must be invertible. -/
theorem relative (unit : IsUnit (O * T * R * P).det) :
    (O * (c • R) * T * P * (O * T * R * P)⁻¹).det = c^n := by
  rw [Matrix.det_mul, scale, mul_assoc, mul_comm (O * T * R * P).det,
    Matrix.det_nonsing_inv_mul_det _ unit, mul_one]

/-- Commutation predicts proportionality of every entry. -/
theorem proportional (comm : T * R = R * T) :
    O * (c • R) * T * P = c • (O * T * R * P) := by
  rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.smul_mul,
    Matrix.mul_assoc O R T, ← comm, ← Matrix.mul_assoc O T R]

/-- A transit through a smaller linear space makes the unmodified
table singular regardless of the preparation and readout. -/
theorem smaller {m : ℕ} (lt : m < n)
    (X : Matrix (Fin n) (Fin m) ℂ) (Y : Matrix (Fin m) (Fin n) ℂ)
    (factor : T = X * Y) : (O * T * P).det = 0 := by
  have zero : T.det = 0 := by
    by_contra h
    have full := T.rank_of_isUnit (T.isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr h))
    rw [Fintype.card_fin, factor] at full
    exact lt.not_ge (full ▸ (Matrix.rank_mul_le_left X Y).trans X.rank_le_width)
  rw [Matrix.det_mul, Matrix.det_mul, zero, mul_zero, zero_mul]

assert_no_sorry scale
assert_no_sorry relative
assert_no_sorry proportional
assert_no_sorry smaller

end OPH.Duet.Transit
