import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Artanh
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import ObserverPatchHolography.EinsteinBranch.ObservedSphere

namespace OPH.ReciprocalSeam.ShellLapse

/-- Comparing two labelled marks cancels any constant transfer delay, common
hand frequency and fixed clock origins. The two exposure duties remain. -/
theorem fixed_delay_phase_ratio {a b delay sourceOrigin receiverOrigin
    frequency sourceDuty receiverDuty : ℝ}
    (interval : a < b) (rate : 0 < frequency) (duty : 0 < receiverDuty) :
    ((sourceOrigin + frequency * sourceDuty * b) - (sourceOrigin + frequency * sourceDuty * a)) /
      ((receiverOrigin + frequency * receiverDuty * (b + delay)) -
        (receiverOrigin + frequency * receiverDuty * (a + delay))) =
      sourceDuty / receiverDuty := by
  have h : (receiverOrigin + frequency * receiverDuty * (b + delay)) -
      (receiverOrigin + frequency * receiverDuty * (a + delay)) =
      frequency * receiverDuty * (b - a) := by ring
  rw [h]
  apply (div_eq_div_iff (mul_pos (mul_pos rate duty) (sub_pos.mpr interval)).ne' duty.ne').2
  ring

/-- Some pair of three unit sky directions subtends at most 120 degrees. -/
theorem three_directions {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v w : E) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hw : ‖w‖ = 1) :
    -(1 / 2 : ℝ) ≤ inner ℝ u v ∨ -(1 / 2 : ℝ) ≤ inner ℝ u w ∨
      -(1 / 2 : ℝ) ≤ inner ℝ v w := by
  have h := real_inner_self_nonneg (x := u + v + w)
  simp only [inner_add_left, inner_add_right, real_inner_self_eq_norm_sq,
    hu, hv, hw, real_inner_comm u v, real_inner_comm u w, real_inner_comm v w] at h
  by_contra! h'
  linarith [h'.1, h'.2.1, h'.2.2]

/-- Two waist readings in any common positive area scale and a central proper
clock give the dimensional static radius. Here length is light speed times
the first duration, and the second duration is twice the first. -/
theorem radius_from_relative_waists {scale first second length radius x : ℝ}
    (hScale : 0 < scale) (hFirst : 0 < first) (hSecond : 0 < second)
    (hx : 0 < x) (clock : 2 * radius * x = length)
    (atT : first = scale * Real.tanh x ^ 2)
    (atDoubleT : second = scale * Real.tanh (2 * x) ^ 2) :
    radius = length / (2 * Real.artanh (Real.sqrt (2 * Real.sqrt (first / second) - 1))) := by
  have hDouble := EinsteinBranch.ObservedSphere.deSitter_diamond_double_duration hScale atT atDoubleT
  have hInv := EinsteinBranch.ObservedSphere.horizon_area_from_diamond_pair hScale hFirst hSecond hDouble
  have hn : 2 * Real.sqrt (first / second) - 1 ≠ 0 := by
    intro zero
    rw [zero, div_zero] at hInv
    exact hScale.ne' hInv
  have hSquare : 2 * Real.sqrt (first / second) - 1 = Real.tanh x ^ 2 :=
    mul_left_cancel₀ hScale.ne' (((eq_div_iff hn).mp hInv).trans atT)
  have ht : 0 ≤ Real.tanh x := by
    rw [Real.tanh_eq_sinh_div_cosh]
    exact div_nonneg (Real.sinh_nonneg_iff.mpr hx.le) (Real.cosh_pos x).le
  rw [hSquare, Real.sqrt_sq ht, Real.artanh_tanh]
  apply (eq_div_iff (by positivity : (2 : ℝ) * x ≠ 0)).2
  linarith only [clock]

end OPH.ReciprocalSeam.ShellLapse
