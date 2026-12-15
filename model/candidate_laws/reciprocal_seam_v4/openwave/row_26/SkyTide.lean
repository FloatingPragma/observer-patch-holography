import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite two-rim implications. In the reference geometry x = q/r,
B = q/r³ = x + x³. The shared source M, the rim calibration and the
integrated optical relation between Y₁ − Y₂ and the tail W are inputs. -/

namespace ReciprocalSeam.SkyTide

variable {B₁ B₂ D₁ D₂ x₁ x₂ M W e z δ : ℝ}

def Y (B D M x : ℝ) : ℝ := B * (D - M) + 2 * M * x^3

/-- The strict comparison of the two geometric differences is a check
on the chosen rims, independent of the material response. -/
theorem rim_test (order : x₂ < x₁) (inner : B₁ = x₁ + x₁^3)
    (outer : B₂ = x₂ + x₂^3) :
    B₁ - B₂ < 2 * (x₁^3 - x₂^3) ↔ 1 < x₁^2 + x₁*x₂ + x₂^2 := by
  rw [inner, outer]
  have pos := sub_pos.mpr order
  constructor
  · intro step
    apply lt_of_not_ge
    intro opposite
    linarith only [step, mul_le_mul_of_nonneg_left opposite pos.le]
  · intro step
    linarith only [mul_lt_mul_of_pos_left step pos]

theorem null_order (source : 0 < M) (rims : B₁ - B₂ < 2 * (x₁^3 - x₂^3))
    (geometry : Y B₁ D₁ M x₁ - Y B₂ D₂ M x₂ = W) (null : W = 0) :
    B₁ * D₁ < B₂ * D₂ := by
  unfold Y at geometry
  linarith only [geometry, null, mul_lt_mul_of_pos_left rims source]

theorem no_common_positive (source : 0 < M) (order : B₂ < B₁)
    (rims : B₁ - B₂ < 2 * (x₁^3 - x₂^3))
    (geometry : Y B₁ D₁ M x₁ - Y B₂ D₂ M x₂ = W) (null : W = 0)
    (positive : 0 < D₁) : D₁ ≠ D₂ := by
  have h := null_order source rims geometry null
  intro same
  rw [← same] at h
  exact (mul_lt_mul_of_pos_right order positive).asymm h

/-- δ allows error in the integrated identity, z in the observed tail. -/
theorem error_budget (inner : 0 < B₁) (outer : 0 < B₂)
    (geometry : |Y B₁ D₁ M x₁ - Y B₂ D₂ M x₂ - W| ≤ δ)
    (tail : |W| ≤ z) (first : |D₁ - M| ≤ e) (second : |D₂ - M| ≤ e) :
    2 * M * (x₁^3 - x₂^3) ≤ (B₁ + B₂) * e + z + δ := by
  have lo := mul_le_mul_of_nonneg_left (abs_le.mp first).1 inner.le
  have hi := mul_le_mul_of_nonneg_left (abs_le.mp second).2 outer.le
  unfold Y at geometry
  linarith only [lo, hi, (abs_le.mp geometry).2, (abs_le.mp tail).2]

/-- Opposite errors of equal size attain the budget with exact geometry. -/
theorem sharp (match_tail : 2 * M * (x₁^3 - x₂^3) = (B₁ + B₂) * e + z) :
    Y B₁ (M - e) M x₁ - Y B₂ (M + e) M x₂ = z := by
  unfold Y
  linarith only [match_tail]

theorem transfer (inner : 0 < B₁) (outer : 0 < B₂)
    (geometry : Y B₁ D₁ M x₁ - Y B₂ D₂ M x₂ = W)
    (target : W = 2 * M * (x₁^3 - x₂^3)) :
    D₁ = M ↔ D₂ = M := by
  unfold Y at geometry
  have same : B₁ * (D₁ - M) = B₂ * (D₂ - M) := by linarith only [geometry, target]
  constructor
  · intro h
    rw [h, sub_self, mul_zero] at same
    exact sub_eq_zero.mp ((mul_eq_zero.mp same.symm).resolve_left outer.ne')
  · intro h
    rw [h, sub_self, mul_zero] at same
    exact sub_eq_zero.mp ((mul_eq_zero.mp same).resolve_left inner.ne')

assert_no_sorry rim_test
assert_no_sorry null_order
assert_no_sorry no_common_positive
assert_no_sorry error_budget
assert_no_sorry sharp
assert_no_sorry transfer

end ReciprocalSeam.SkyTide
