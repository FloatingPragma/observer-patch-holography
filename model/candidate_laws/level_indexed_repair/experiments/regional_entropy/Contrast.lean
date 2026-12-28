import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic

namespace TwoObserverContrast
open Real

/-- The population weights are (θ/2,(1-θ)/2,(1-θ)/2,θ/2). -/
noncomputable def average (a b c d t : ℝ) : ℝ :=
  (t*(a+d) + (1-t)*(b+c))/2

noncomputable def contrast (a b c d : ℝ) := a+d-b-c

noncomputable def entropy (t : ℝ) : ℝ :=
  -(t/2 * log (t/2)) - (1-t/2)*log (1-t/2)

theorem mean_derivative (a b c d t : ℝ) :
    HasDerivAt (average a b c d) (contrast a b c d / 2) t := by
  have hi := hasDerivAt_id t
  have h := ((hi.mul_const (a+d)).add
    (((hasDerivAt_const t (1:ℝ)).sub hi).mul_const (b+c))).div_const 2
  convert h using 1
  dsimp [average, contrast]
  ring

theorem entropy_at_full_reference : HasDerivAt entropy (log 3 / 2) (1/2) := by
  have hu : HasDerivAt (fun t : ℝ => t/2) (1/2) (1/2) := by
    simpa using (hasDerivAt_id ((1:ℝ)/2)).div_const 2
  have hv := (hasDerivAt_const ((1:ℝ)/2) (1:ℝ)).sub hu
  have h := (hu.mul (hu.log (by norm_num))).neg.sub (hv.mul (hv.log (by norm_num)))
  have hlog : log ((3:ℝ)/4) - log (1/4) = log 3 := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  convert h using 1
  simp only [Pi.sub_apply]
  norm_num at hlog ⊢ <;> linarith

/-- Necessary observed area interaction under the physical stationarity premise. -/
theorem area_constraint (a b c d η : ℝ)
    (stationary : deriv entropy (1/2) + η * deriv (average a b c d) (1/2) = 0) :
    η * contrast a b c d = -log 3 := by
  rw [entropy_at_full_reference.deriv, (mean_derivative ..).deriv] at stationary
  linarith

theorem additive_readings (u v x y : ℝ) :
    contrast (u+x) (u+y) (v+x) (v+y) = 0 := by unfold contrast; ring

end TwoObserverContrast
