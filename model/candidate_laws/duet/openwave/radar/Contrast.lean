import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Recovering a phase from four pairs of contrast readings

The two fixed columns describe an unknown linear response. Each pair of
readings may have its own amplitude. The response model and equal phase
spacing are premises, and the statements concern exact probabilities.
-/

namespace OPH.Duet.Contrast

noncomputable section

open Real

def wedge (u v : ℝ × ℝ) : ℝ := u.1 * v.2 - u.2 * v.1

def reading (u v : ℝ × ℝ) (b x : ℝ) : ℝ × ℝ :=
  (b * (u.1 * cos x + v.1 * sin x), b * (u.2 * cos x + v.2 * sin x))

/-- A common linear response contributes only its determinant to each wedge. -/
theorem wedge_reading (u v : ℝ × ℝ) (a b x y : ℝ) :
    wedge (reading u v a x) (reading u v b y) =
      a * b * wedge u v * sin (y - x) := by
  simp only [reading, wedge, sin_sub]
  ring

variable (u v : ℝ × ℝ) (a b c d x δ : ℝ)

/-- The unknown amplitudes, response and initial phase cancel. This
identity holds even when the observed denominator vanishes. -/
theorem cross :
    let p := reading u v a x
    let q := reading u v b (x + δ)
    let r := reading u v c (x + 2*δ)
    let s := reading u v d (x + 3*δ)
    wedge p r * wedge q s = 4 * cos δ ^ 2 * (wedge p q * wedge r s) := by
  dsimp only
  rw [wedge_reading, wedge_reading, wedge_reading, wedge_reading,
    add_sub_cancel_left, show x + 3*δ - (x + δ) = 2*δ by ring,
    add_sub_cancel_left, show x + 3*δ - (x + 2*δ) = δ by ring, sin_two_mul]
  ring

/-- A nonzero observed reference product permits the ratio. -/
theorem ratio :
    let p := reading u v a x
    let q := reading u v b (x + δ)
    let r := reading u v c (x + 2*δ)
    let s := reading u v d (x + 3*δ)
    wedge p q * wedge r s ≠ 0 →
      (wedge p r * wedge q s) / (wedge p q * wedge r s) = 4 * cos δ ^ 2 := by
  intro p q r s h
  exact (div_eq_iff h).mpr (cross u v a b c d x δ)

/-- Positive intermediate amplitudes preserve the sign of the cosine.
Thus a negative cosine is distinguishable from a positive one even with
the same squared ratio. -/
theorem orientation (hb : 0 < b) (hc : 0 < c) :
    let p := reading u v a x
    let q := reading u v b (x + δ)
    let r := reading u v c (x + 2*δ)
    wedge p q ≠ 0 → (wedge p r / wedge p q < 0 ↔ cos δ < 0) := by
  intro p q r h
  have rel : wedge p r / wedge p q = (2*c / b) * cos δ := by
    apply (div_eq_iff h).mpr
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, eq_div_iff hb.ne']
    dsimp only [p, q, r]
    rw [wedge_reading, wedge_reading, add_sub_cancel_left, add_sub_cancel_left, sin_two_mul]
    ring
  have pos : 0 < 2*c / b := div_pos (mul_pos (by norm_num) hc) hb
  rw [rel]
  exact ⟨fun neg => lt_of_not_ge fun nn => (not_lt_of_ge (mul_nonneg pos.le nn)) neg,
    mul_neg_of_pos_of_neg pos⟩

/-- The magnitude is unique on the principal interval when both
the squared ratio and its orientation are used. -/
theorem magnitude (hb : 0 < b) (hc : 0 < c) (principal : |δ| ≤ π) :
    let p := reading u v a x
    let q := reading u v b (x + δ)
    let r := reading u v c (x + 2*δ)
    let s := reading u v d (x + 3*δ)
    let R := (wedge p r * wedge q s) / (wedge p q * wedge r s)
    wedge p q * wedge r s ≠ 0 →
      arccos (if wedge p r / wedge p q < 0 then -√(R/4) else √(R/4)) = |δ| := by
  intro p q r s R h
  have scale : R / 4 = cos δ ^ 2 := by
    have hr : R = 4 * cos δ ^ 2 := ratio u v a b c d x δ h
    rw [hr]
    ring
  have sign := orientation u v a b c x δ hb hc (left_ne_zero_of_mul h)
  have response : (if wedge p r / wedge p q < 0 then -√(R/4) else √(R/4)) = cos |δ| := by
    rw [scale, sqrt_sq_eq_abs, cos_abs]
    split
    · rename_i neg
      rw [abs_of_neg (sign.mp neg), neg_neg]
    · rename_i nn
      exact abs_of_nonneg (le_of_not_gt (mt sign.mpr nn))
  rw [response, arccos_cos (abs_nonneg _) principal]

assert_no_sorry wedge_reading
assert_no_sorry cross
assert_no_sorry ratio
assert_no_sorry orientation
assert_no_sorry magnitude

end

end OPH.Duet.Contrast
