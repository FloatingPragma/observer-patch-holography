import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.WordOrderBoundary

/-- Joint entropy of the two individually fair and decoded bits. -/
noncomputable def journalEntropy (t : ℝ) : ℝ :=
  Real.log 2 - t * Real.log t - (1-t) * Real.log (1-t)

theorem recorded_slope :
    HasDerivAt journalEntropy (-Real.log 3) (3/4) := by
  have u := hasDerivAt_id ((3 : ℝ)/4)
  have v := (hasDerivAt_const ((3:ℝ)/4) (1:ℝ)).sub u
  have a := (hasDerivAt_const ((3:ℝ)/4) (Real.log 2)).sub
      (u.mul (u.log (by norm_num)))
  have h := a.sub (v.mul (v.log (by norm_num)))
  have logRatio : Real.log ((3:ℝ)/4) - Real.log (1/4) = Real.log 3 := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  convert h using 1
  simp only [Pi.sub_apply]
  norm_num at logRatio ⊢
  linarith

theorem constant_boundary_residual (area eta : ℝ) :
    deriv journalEntropy (3/4) + eta * deriv (fun _ : ℝ => area) (3/4) ≠ 0 := by
  rw [recorded_slope.deriv, deriv_const]
  have h : 0 < Real.log (3:ℝ) := Real.log_pos (by norm_num)
  linarith

assert_no_sorry recorded_slope
assert_no_sorry constant_boundary_residual
end OPH.WordOrderBoundary
