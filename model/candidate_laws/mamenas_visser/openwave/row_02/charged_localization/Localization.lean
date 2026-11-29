import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargedLocalization

/-- The positive band gap has nonzero cosine. Its rest frequency requires the shift cosine to be one. -/
theorem rest_shift (c s : ℝ) (hc : c ≠ 0) (hb : c = c*s) : s = 1 := by
  apply mul_left_cancel₀ hc
  simpa using hb.symm

/-- At the two rest momenta, site probabilities alternate between (1+c)/n and (1-c)/n. -/
theorem balanced_window (n w c : ℝ) (hn : n ≠ 0) :
    (w/2) * ((1+c)/n + (1-c)/n) = w/n := by
  field_simp
  ring

theorem rest_ipr (n c : ℝ) (hn : 0 < n) (hc : |c| ≤ 1) :
    (n/2) * (((1+c)/n)^2 + ((1-c)/n)^2) ≤ 2/n := by
  have hp : ((1:ℝ)-c)*(1+c) ≥ 0 := by
    apply mul_nonneg <;> linarith [abs_le.mp hc |>.1, abs_le.mp hc |>.2]
  have hid : (n/2) * (((1+c)/n)^2 + ((1-c)/n)^2) = (1+c^2)/n := by
    field_simp
    ring
  rw [hid]
  apply (div_le_div_iff_of_pos_right hn).2
  nlinarith

end OPH.MamenasVisser.ChargedLocalization
