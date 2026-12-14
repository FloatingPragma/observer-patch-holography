import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite sign and compactness bounds. Identification of the proper balls,
their dimensions, the regional entropy and ceiling are physical hypotheses. -/

namespace ReciprocalSeam.FiniteSurplus

/-- a is the flat area's price. k is R / Rflat at the target volume.
The errors allow a reference excess area, a difference between
the volume ceilings and slack at the two ends. -/
theorem deficit (s₀ s₁ c₀ c₁ a₀ a k L e₀ e₁ ev ea : ℝ)
    (gain : L ≤ s₁ - s₀)
    (reference : c₀ - (s₀ + a₀) ≤ e₀)
    (target : s₁ + a * k^2 ≤ c₁ + e₁)
    (matchV : c₁ - c₀ ≤ ev)
    (matchA : a₀ - a ≤ ea) :
    L - e₀ - e₁ - ev - ea ≤ a * (1 - k^2) := by
  linarith only [gain, reference, target, matchV, matchA]

/-- On one shell let x=r/R, y=dr/dℓ, b a positive lower bound on y.
The right hand side bounds 2m(r)/R by its surface value h. -/
theorem shell (x y b h : ℝ) (hx : 0 ≤ x) (hb : 0 < b) (hy : b ≤ y)
    (cap : x * (1 - y^2) ≤ h) (hh : 0 ≤ h) :
    b * (1+b) * (x * (1/y - 1)) ≤ h := by
  have pos := hb.trans_le hy
  by_cases small : y ≤ 1
  · have u : 0 ≤ x * (1/y - 1) :=
      mul_nonneg hx (sub_nonneg.mpr ((le_div_iff₀ pos).2 (by linarith)))
    have v := mul_le_mul hy (show 1+b ≤ 1+y by linarith)
      (by linarith : 0 ≤ 1+b) pos.le
    refine (mul_le_mul_of_nonneg_right v u).trans ?_
    convert cap using 1
    field_simp
    ring
  · have u : x * (1/y - 1) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos hx
        (sub_nonpos.mpr ((div_le_iff₀ pos).2 (by linarith)))
    exact (mul_nonpos_of_nonneg_of_nonpos (by positivity) u).trans hh

/-- The exact relative excess volume is 1/k³-1. -/
theorem ratio (k I : ℝ) (pos : 0 < k) (vol : I*k^3 = 1) :
    3/2 * (1-k^2) ≤ I-1 := by
  apply le_of_mul_le_mul_right _ (show 0 < k^3 by positivity)
  have a : 0 ≤ (1-k)^2 * (3*k^3+6*k^2+4*k+2) := by positivity
  linarith only [a, vol]

/-- Shell weights integrate 3x dx. Within each shell use a mean-value
point for x(1/y−1). Only the displayed finite identities are needed. -/
theorem compactness {ι : Type*} [Fintype ι] (w x y : ι → ℝ) (b h k I : ℝ)
    (hw : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 3/2)
    (hx : ∀ i, 0 ≤ x i) (hb : 0 < b) (hy : ∀ i, b ≤ y i)
    (mass : ∀ i, x i * (1 - y i ^ 2) ≤ h) (hh : 0 ≤ h)
    (hk : 0 < k) (vol : I*k^3 = 1)
    (survey : ∑ i, w i * (x i * (1 / y i - 1)) = I-1) :
    b * (1+b) * (1-k^2) ≤ h := by
  have bound : b * (1+b) * (I-1) ≤ 3/2 * h := by
    rw [← survey, ← norm, Finset.mul_sum, Finset.sum_mul]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [mul_left_comm]
    exact mul_le_mul_of_nonneg_left (shell _ _ _ _ (hx i) hb (hy i) (mass i) hh) (hw i)
  linarith only [bound, mul_le_mul_of_nonneg_left (ratio k I hk vol)
    (show 0 ≤ b * (1+b) by positivity)]

assert_no_sorry deficit
assert_no_sorry compactness

end ReciprocalSeam.FiniteSurplus
