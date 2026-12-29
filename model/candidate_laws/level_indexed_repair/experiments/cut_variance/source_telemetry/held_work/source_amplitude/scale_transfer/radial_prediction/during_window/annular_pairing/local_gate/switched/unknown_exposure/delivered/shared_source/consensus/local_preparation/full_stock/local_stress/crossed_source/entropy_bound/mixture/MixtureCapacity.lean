import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Tactic

namespace OPH.MixtureCapacity

/-- For perfectly distinguishable endpoints the normalized block spectra give
the affine endpoint mean plus binary entropy. Add any fixed per-case mean meter
and subtract any affine capacity: only a constant slope is added. -/
private theorem slope (offset slope t : ℝ) (hz : t ≠ 0) (ho : t ≠ 1) :
    deriv (fun x => offset + slope * x + Real.binEntropy x) t =
      slope + (Real.log (1-t) - Real.log t) := by
  have h := ((hasDerivAt_const t offset).add ((hasDerivAt_id t).const_mul slope)).add
      (Real.hasDerivAt_binEntropy hz ho)
  simpa using h.deriv

/-- With both quarter preparations funded, at least one stationarity
residual is as large as log 3 even if the unknown affine slope can be fitted. -/
theorem two_local_slopes (offset k ε : ℝ)
    (first : |deriv (fun x => offset + k*x + Real.binEntropy x) (1/4)| ≤ ε)
    (second : |deriv (fun x => offset + k*x + Real.binEntropy x) (3/4)| ≤ ε) :
    Real.log 3 ≤ ε := by
  rw [slope offset k _ (by norm_num) (by norm_num)] at first second
  have logRatio : Real.log (3/4) - Real.log (1/4) = Real.log 3 := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  rw [show (1:ℝ)-1/4 = 3/4 by norm_num, logRatio] at first
  rw [show (1:ℝ)-3/4 = 1/4 by norm_num] at second
  rcases abs_le.mp first with ⟨_, h₁⟩
  rcases abs_le.mp second with ⟨h₂, _⟩
  linarith

/-- Endpoint headroom and a nonlinear capacity can absorb a positive mixture
contrast. This uses the ceiling only at the mixed preparation. -/
theorem midpoint_area_budget (s₀ s₁ sₘ a₀ a₁ aₘ c₀ c₁ cₘ η gap : ℝ)
    (info : gap ≤ sₘ - (s₀+s₁)/2) (ceiling : sₘ + η*aₘ ≤ cₘ) :
    gap ≤ ((c₀-s₀-η*a₀) + (c₁-s₁-η*a₁))/2 + (cₘ-(c₀+c₁)/2)
        + η*((a₀+a₁)/2-aₘ) := by
  nlinarith only [info, ceiling]

end OPH.MixtureCapacity
