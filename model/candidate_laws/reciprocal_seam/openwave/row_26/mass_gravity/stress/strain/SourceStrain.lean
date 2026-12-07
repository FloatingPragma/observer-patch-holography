import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic

/-! A stationary source is compared to an equal mixture of even and odd
references. All derivatives are with respect to a common physical log length. -/
namespace OPH.ReciprocalSeam.SourceStrain

theorem matched_work (guard even odd : ℝ) :
    guard - (even + odd)/2 = (guard - even) - (odd - even)/2 := by ring

/-- The guard-to-even difference and the odd-to-even gap both contribute
to the homogeneous virtual-work trace. -/
theorem signed_source {offset gap : ℝ → ℝ} {s offsetSlope gapSlope : ℝ}
    (baseline : HasDerivAt offset offsetSlope s)
    (splitting : HasDerivAt gap gapSlope s) :
    (offset s - gap s/2) - deriv (fun y => offset y - gap y/2) s =
    (offset s - offsetSlope) - (gap s - gapSlope)/2 := by
  have joint : HasDerivAt (fun y => offset y - gap y/2) (offsetSlope-gapSlope/2) s :=
    baseline.sub (splitting.div_const 2)
  rw [joint.deriv]
  ring

end OPH.ReciprocalSeam.SourceStrain
