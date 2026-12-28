import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace SharedBoundaryContrast

noncomputable def term (p : ℝ) := -(p * Real.log p)

/-- Two moving classes, with their sizes recorded at the uniform reference. -/
noncomputable def entropy (a b c t : ℝ) :=
  term (a + t / 16) + term (b - t / 16) + c

theorem slope (a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    HasDerivAt (entropy a b c) ((Real.log b - Real.log a) / 16) 0 := by
  have hd := (hasDerivAt_id (0:ℝ)).div_const 16
  have u := (hasDerivAt_const (0:ℝ) a).add hd
  have v := (hasDerivAt_const (0:ℝ) b).sub hd
  have du := (u.mul (u.log (by simpa using ha))).neg
  have dv := (v.mul (v.log (by simpa using hb))).neg
  convert (du.add dv).add_const c using 1
  simp [Pi.add_apply, Pi.sub_apply]
  field_simp [ha, hb]
  ring

theorem slopes (c d : ℝ) :
    deriv (entropy (1/16) (3/16) c) 0 = Real.log 3 / 16 ∧
    deriv (entropy (1/16) (1/16) d) 0 = 0 := by
  constructor
  · rw [(slope _ _ _ (by norm_num) (by norm_num)).deriv]
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  · rw [(slope _ _ _ (by norm_num) (by norm_num)).deriv]
    ring

/-- Both residuals use the same independently calibrated area derivative g. -/
theorem residual_difference (c d g : ℝ) :
    (deriv (entropy (1/16) (3/16) c) 0 + g) -
      (deriv (entropy (1/16) (1/16) d) 0 + g) = Real.log 3 / 16 := by
  rw [(slopes c d).1, (slopes c d).2]
  ring

theorem residual_floor (c d g e : ℝ)
    (passive : |deriv (entropy (1/16) (3/16) c) 0 + g| ≤ e)
    (delivered : |deriv (entropy (1/16) (1/16) d) 0 + g| ≤ e) :
    Real.log 3 / 32 ≤ e := by
  have h := residual_difference c d g
  rw [abs_le] at passive delivered
  linarith

/-- With the reporter, splitting the eight-setting class adds a (7,1) pair.
The other changing singleton pair has zero slope at the reference. -/
theorem full_slope (c : ℝ) : HasDerivAt
    (fun t => entropy (7/16) (1/16) 0 t + entropy (1/16) (1/16) c t)
    (-(Real.log 7) / 16) 0 := by
  have h := (slope (7/16) (1/16) 0 (by norm_num) (by norm_num)).add
    (slope (1/16) (1/16) c (by norm_num) (by norm_num))
  have hlog : Real.log ((1:ℝ)/16) - Real.log (7/16) = -Real.log 7 := by
    rw [show (7:ℝ)/16 = 7*(1/16) by ring, Real.log_mul (by norm_num) (by norm_num)]
    ring
  rwa [hlog, sub_self, zero_div, add_zero] at h

/-- Least common tolerance compatible with the two *complete* compact record
derivatives if the separately measured area response is unchanged. -/
theorem complete_residual_floor (g e : ℝ)
    (passive : |Real.log 3 / 16 + g| ≤ e)
    (tagged : |-Real.log 7 / 16 + g| ≤ e) : Real.log 21 / 32 ≤ e := by
  have h : Real.log (21:ℝ) = Real.log 3 + Real.log 7 := by
    rw [show (21:ℝ) = 3*7 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
  rw [abs_le] at tagged passive
  rw [h]
  linarith

end SharedBoundaryContrast
