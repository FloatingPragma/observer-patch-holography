import ObserverPatchHolography.EinsteinBranch.SparseRecordDefectWitness
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.PaidRecovery

open OPH.EinsteinBranch

/-- Y=0 resolves the bit, Y=1 erases it. Under equal exposure the
four journal classes of the labelled source have weight one quarter each. -/
theorem fair_channel (a : Fin 2) (r : Option (Fin 2)) :
    recordWeight (1/2) a r = (match r with
      | none => 1/4
      | some b => if a = b then 1/4 else 0) := by
  cases r with
  | none => norm_num [recordWeight]
  | some b => by_cases h : a = b <;> norm_num [recordWeight, h]

theorem fair_least_error :
    IsLeast (Set.range fun R : RandomizedPredictor => randErr (1/2) R) (1/4) := by
  convert recordDefect_isLeast_randomized (1/2) (by norm_num) using 1
  norm_num [recordDefect]

/-- A randomized guess of 1 with probability g on the erased fibre.
The other two words allow certain decisions. -/
theorem biased_error (t g : ℝ) :
    (t*(1-g)+(1-t)*g)/2 = t/2 + g*(1-2*t)/2 := by ring

noncomputable def missing (t : ℝ) := -(t * Real.log t + (1-t) * Real.log (1-t))/2

/-- Conditional entropy of the named source bit on the three recorded words. -/
theorem missing_derivative {t : ℝ} (ht : 0 < t) (hu : t < 1) :
    HasDerivAt missing (Real.log ((1-t)/t)/2) t := by
  have hpos : 0 < 1-t := by linarith
  have h : HasDerivAt (fun u : ℝ => 1-u) (-1) t := by
    simpa using (hasDerivAt_id t).const_sub 1
  have da := (hasDerivAt_id t).mul (Real.hasDerivAt_log (ne_of_gt ht))
  have db := h.mul (h.log (ne_of_gt hpos))
  have diff := ((da.add db).neg.div_const 2)
  change HasDerivAt missing _ t at diff
  convert diff using 1
  rw [Real.log_div (ne_of_gt hpos) (ne_of_gt ht)]
  simp only [id_eq]
  field_simp [ne_of_gt ht, ne_of_gt hpos]
  ring

/-- At any finite proposed gain choose a fully supported exposure. For
t'=t on the family parameter, the omitted entropy rate is larger than
C times the actual optimal guessing error t/2. -/
theorem no_uniform_gain (C : ℝ) (hC : 0 ≤ C) :
    ∃ t : ℝ, 0 < t ∧ t < 1/2 ∧ C*(t/2) < t*(Real.log ((1-t)/t)/2) := by
  let v := Real.exp (C+1)
  have hv : 1 < v := Real.one_lt_exp_iff.mpr (by linarith)
  have hd : 0 < 1+v := by linarith
  let t : ℝ := 1/(1+v)
  have ht : 0 < t := one_div_pos.mpr hd
  have small : t < 1/2 := by
    exact (div_lt_div_iff₀ hd (by norm_num : (0:ℝ)<2)).mpr (by linarith)
  have odds : (1-t)/t = v := by
    dsimp [t]
    field_simp [ne_of_gt hd]
    ring
  refine ⟨t, ht, small, ?_⟩
  rw [odds, show Real.log v = C+1 from Real.log_exp _]
  nlinarith

/-- Under matched proper volume, the measured area interaction fixes the
log odds of a stationary reference when k unresolved fibres contribute. -/
theorem stationary_contrast (k logOdds gain areaDifference : ℝ)
    (stationary : k*logOdds/2 + gain*areaDifference/2 = 0) :
    gain*areaDifference = -k*logOdds := by linarith

end OPH.PaidRecovery
