import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.RegionalModularReference

/-- An ordinary energy marker acts on a single regional energy outcome.
The paper identifies this likelihood with the conditional trace of the native action. -/
def ratio (β y : ℝ) : ℝ := 1 - β*y

theorem unit_calibration (β y : ℝ) : ratio β y - ratio β (y+1) = β := by
  unfold ratio
  ring

theorem observable_energy (β y : ℝ) (h : β ≠ 0) : (1-ratio β y)/β = y := by
  unfold ratio
  field_simp
  ring

theorem relative_modular_score {p β y : ℝ} (hp : 0 < p) (hr : 0 < ratio β y) :
    -Real.log (p * ratio β y) - (-Real.log p) = -Real.log (ratio β y) := by
  rw [Real.log_mul hp.ne' hr.ne']
  ring

theorem modular_tangent (y : ℝ) :
    HasDerivAt (fun β : ℝ => -Real.log (ratio β y)) y 0 := by
  have h := ((hasDerivAt_const (0:ℝ) (1:ℝ)).sub ((hasDerivAt_id (0:ℝ)).mul_const y))
  simpa [ratio, id] using (h.log (by simp)).neg

/-- A boundary contact receives half the end-point assignment under a local clock-rate variation.
The single-body energy inside already includes the full diagonal degree term. -/
theorem crossing_correction (κ i o z odd : ℝ) :
    ((4*κ)*(i+o-2*z)+odd)/2-(4*κ+1/2)*i =
       2*κ*o-(2*κ+1/2)*i-4*κ*z+odd/2 := by ring

theorem regional_work (localWork stock boundary meanEnergy β : ℝ) (h : β ≠ 0) :
    meanEnergy+(1-ratio β (localWork+stock-meanEnergy))/β-stock+boundary =
      localWork+boundary := by
  rw [observable_energy _ _ h]
  ring

theorem log_above_linear {β y : ℝ} (hb : 0 < β) (hr : 0 < ratio β y) :
    y ≤ -Real.log (ratio β y)/β := by
  apply (le_div_iff₀ hb).mpr
  have h := Real.log_le_sub_one_of_pos hr
  unfold ratio at h ⊢
  linarith [mul_comm y β]

/-- Concavity bounds every calibrated logarithmic response by the full-strength endpoint. -/
theorem log_mixture_ceiling {s r : ℝ} (hs : 0 < s) (hs' : s ≤ 1) (hr : 0 < r) :
    -Real.log (1-s+s*r)/s ≤ -Real.log r := by
  have h := strictConcaveOn_log_Ioi.concaveOn.2 (Set.mem_Ioi.mpr (zero_lt_one' ℝ))
    (Set.mem_Ioi.mpr hr) (sub_nonneg.mpr hs') hs.le (sub_add_cancel 1 s)
  simp [smul_eq_mul] at h
  exact (div_le_iff₀ hs).mpr (by linarith [mul_comm s (Real.log r)])

theorem optical_ceiling {M M₀ lens mass : ℝ} (base : M ≤ (14/5)*M₀)
    (optical : lens ≤ (1001/999)*M) (required : (14/5)*M₀ < mass)
    (observed : (1001/999)*mass ≤ lens) : False := by linarith

assert_no_sorry unit_calibration
assert_no_sorry observable_energy
assert_no_sorry relative_modular_score
assert_no_sorry modular_tangent
assert_no_sorry crossing_correction
assert_no_sorry regional_work
assert_no_sorry log_above_linear
assert_no_sorry log_mixture_ceiling
assert_no_sorry optical_ceiling
#print axioms unit_calibration
#print axioms observable_energy
#print axioms relative_modular_score
#print axioms modular_tangent
#print axioms crossing_correction
#print axioms regional_work
#print axioms log_above_linear
#print axioms log_mixture_ceiling
#print axioms optical_ceiling

end OPH.EinsteinBranch.RegionalModularReference
