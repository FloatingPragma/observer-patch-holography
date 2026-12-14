import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional scalar inversion for two pitches on a spherical ray survey.
The ray equations, common intercept and calibrated speed slopes are inputs. -/

namespace ReciprocalSeam.SpeedArea

def contrast (d₁ d₂ t₁ t₂ j₁ j₂ : ℝ) :=
  3*(t₁-t₂) + (d₁-2)*j₁ - (d₂-2)*j₂

/-- B is the volume slope less three times the fractional rim radius slope. -/
theorem eliminate {B C q₁ q₂ d₁ d₂ t₁ t₂ j₁ j₂ : ℝ}
    (hj₁ : j₁ = B-3*q₁) (hj₂ : j₂ = B-3*q₂)
    (ht₁ : t₁ = C+(d₁-2)*q₁) (ht₂ : t₂ = C+(d₂-2)*q₂) :
    (d₁-d₂)*B = contrast d₁ d₂ t₁ t₂ j₁ j₂ := by
  unfold contrast
  rw [ht₁, ht₂, hj₁, hj₂]
  ring

theorem unique {B B' d₁ d₂ z : ℝ} (hd : d₁ ≠ d₂)
    (a : (d₁-d₂)*B = z) (b : (d₁-d₂)*B' = z) : B = B' :=
  mul_left_cancel₀ (sub_ne_zero.mpr hd) (a.trans b.symm)

/-- Exact speed slopes. Duration and bearing errors are per pitch.
Keeping the gap on the left also covers equal slopes. -/
theorem error {B B' d₁ d₂ t₁ t₂ j₁ j₂ t₁' t₂' j₁' j₂' ε δ : ℝ}
    (a : (d₁-d₂)*B = contrast d₁ d₂ t₁ t₂ j₁ j₂)
    (b : (d₁-d₂)*B' = contrast d₁ d₂ t₁' t₂' j₁' j₂')
    (u : |t₁-t₁'| ≤ ε) (v : |t₂-t₂'| ≤ ε)
    (r : |j₁-j₁'| ≤ δ) (s : |j₂-j₂'| ≤ δ) :
    |d₁-d₂| * |B-B'| ≤ 6*ε + (|d₁-2|+|d₂-2|)*δ := by
  have h : (d₁-d₂)*(B-B') =
      3*((t₁-t₁')-(t₂-t₂')) + (d₁-2)*(j₁-j₁') - (d₂-2)*(j₂-j₂') := by
    rw [mul_sub, a, b]
    unfold contrast
    ring
  rw [← abs_mul, h]
  apply le_trans (abs_sub _ _)
  apply le_trans (add_le_add_left (abs_add_le _ _) _)
  rw [abs_mul, abs_mul, abs_mul, abs_of_pos (by linarith : (0 : ℝ) < 3)]
  linarith only [abs_sub (t₁-t₁') (t₂-t₂'), u, v,
    mul_le_mul_of_nonneg_left r (abs_nonneg (d₁-2)),
    mul_le_mul_of_nonneg_left s (abs_nonneg (d₂-2))]

assert_no_sorry eliminate
assert_no_sorry unique
assert_no_sorry error

end ReciprocalSeam.SpeedArea
