import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
An address spectral test and the signatures of detector timing.
The nonnegative stationary decomposition is an explicit premise.
-/

namespace ReciprocalSeam.OW23.PriceSpectrum

open Finset Real

/-- The change of a second visitor's local price cancels every common field,
including an unknown stationary offset and the other two launches. -/
theorem crossed_price (E d q : ℝ) :
    (((E + d + q)^2 - (E + d)^2) - ((E + q)^2 - E^2)) / 18 =
    d * q / 9 := by
  ring

/-- Positive harmonics in the one-record mean square displacement
cannot cancel one another. -/
theorem dark {ι : Type*} [Fintype ι] (a w : ι → ℝ)
    (ha : ∀ j, 0 ≤ a j) (hw : ∀ j, 0 < w j)
    (quiet : ∑ j, a j * w j = 0) (i : ι) : a i = 0 := by
  have h : a i * w i ≤ ∑ j, a j * w j :=
    Finset.single_le_sum (f := fun j => a j * w j)
      (fun j _ => mul_nonneg (ha j) (hw j).le) (mem_univ i)
  rw [quiet] at h
  exact le_antisymm (nonpos_of_mul_nonpos_left h (hw i)) (ha i)

/-- For one line w = 2(1 - cos phi). With a nonzero displacement
allowance, only a weighted bound on the bright intensity follows. -/
theorem bounded {ι : Type*} [Fintype ι] (a w : ι → ℝ)
    (ha : ∀ j, 0 ≤ a j) (hw : ∀ j, 0 < w j) (ε : ℝ)
    (upper : ∑ j, a j * w j ≤ ε) (i : ι) : a i ≤ ε / w i := by
  apply (le_div_iff₀ (hw i)).mpr
  exact le_trans (Finset.single_le_sum (f := fun j => a j * w j)
    (fun j _ => mul_nonneg (ha j) (hw j).le) (mem_univ i)) upper

/-- The same detector ambiguity multiplies both quadratures at once. -/
theorem blur (a b t d : ℝ) :
    ((a * cos (t + d) + b * sin (t + d)) +
      (a * cos (t - d) + b * sin (t - d))) / 2 =
      cos d * (a * cos t + b * sin t) := by
  rw [cos_add, cos_sub, sin_add, sin_sub]
  ring

/-- For a positive screening term with squared half scale m in [l,h],
the two outer frequencies resolve at least this fraction of its strength.
The constant price offset cancels. -/
theorem visible_onset (l h m : ℝ) (lo : 0 < l) (gap : l < h)
    (left : l ≤ m) (right : m ≤ h) :
    (h - l) / (2 * (h + l)) ≤ m / (m + l) - m / (m + h) := by
  have hm : 0 < m := lt_of_lt_of_le lo left
  have hh : 0 < h := lt_trans lo gap
  have positive := mul_nonneg (sub_nonneg.mpr gap.le)
    (mul_nonneg (sub_nonneg.mpr left) (sub_nonneg.mpr right))
  field_simp
  linarith

end ReciprocalSeam.OW23.PriceSpectrum
