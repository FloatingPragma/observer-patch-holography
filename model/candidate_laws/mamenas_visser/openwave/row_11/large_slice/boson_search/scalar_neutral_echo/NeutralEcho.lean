import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.NeutralEcho

/-- The two orthogonal compensated address records have neutral amplitudes
    `(y-w)/2` and `(y+w)/2`. The measured opposite-address weight mixes
    their squared responses. -/
noncomputable def neutralNorm (p w y : ℝ) : ℝ :=
  ((1-p)*(y-w)^2 + p*(y+w)^2)/4

theorem equal_neutral_direction (p t : ℝ) : neutralNorm p t t = p*t^2 := by
  unfold neutralNorm
  ring

/-- On a perfectly returned echo, the two neutral commands cancel along one line. -/
theorem matched_neutral_kernel (w y : ℝ) : neutralNorm 0 w y = 0 ↔ y = w := by
  constructor
  · intro hz
    have hsq : (y - w)^2 = 0 := by
      unfold neutralNorm at hz
      simp only [sub_zero, one_mul, zero_mul, add_zero] at hz
      linarith only [hz]
    have hdiff := (pow_eq_zero_iff (by decide : (2 : ℕ) ≠ 0)).mp hsq
    exact sub_eq_zero.mp hdiff
  · rintro rfl
    simp [neutralNorm]

/-- A positive opposite-address weight below unity makes the neutral
    response strictly positive away from the origin. -/
theorem neutral_kernel (p w y : ℝ) (hp : 0 < p) (hq : p < 1) :
    neutralNorm p w y = 0 ↔ w = 0 ∧ y = 0 := by
  constructor
  · intro hz
    have hn := mul_nonneg (by linarith only [hq] : 0 ≤ 1-p) (sq_nonneg (y-w))
    have hm := mul_nonneg hp.le (sq_nonneg (y+w))
    unfold neutralNorm at hz
    have hz₁ : (1-p)*(y-w)^2 = 0 := by linarith only [hz, hn, hm]
    have hz₂ : p*(y+w)^2 = 0 := by linarith only [hz, hn, hm]
    have hd := (pow_eq_zero_iff (by decide : (2 : ℕ) ≠ 0)).mp
      ((mul_eq_zero.mp hz₁).resolve_left (by linarith only [hq]))
    have hs := (pow_eq_zero_iff (by decide : (2 : ℕ) ≠ 0)).mp
      ((mul_eq_zero.mp hz₂).resolve_left hp.ne')
    constructor <;> linarith only [hd, hs]
  · rintro ⟨rfl, rfl⟩
    simp [neutralNorm]

theorem neutral_lower (p w y : ℝ) (hp : p ≤ 1/2) :
    p/2*(w^2+y^2) ≤ neutralNorm p w y := by
  have hn := mul_nonneg (by linarith only [hp] : 0 ≤ 1-2*p) (sq_nonneg (y-w))
  unfold neutralNorm
  have hid : (1-2*p)*(y-w)^2 =
      (1-p)*(y-w)^2+p*(y+w)^2-2*p*(w^2+y^2) := by ring
  rw [hid] at hn
  linarith only [hn]

end OPH.MamenasVisser.NeutralEcho
