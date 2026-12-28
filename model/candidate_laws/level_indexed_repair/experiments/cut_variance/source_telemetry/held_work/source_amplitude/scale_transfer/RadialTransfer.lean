import ObserverPatchHolography.EinsteinBranch.DeepProfileClosure
import Mathlib.Tactic.Ring

namespace OPH.RadialSurvey

/-- The radial covariance alone forces a zero determinant of squared
amplitudes at two masses and two radii. No mass or radius ratio is fitted. -/
theorem deep_minor_zero (L : EinsteinBranch.DeepRegimeLaw) {m n r s : ℝ}
    (hm : 0 < m) (hn : 0 < n) (hr : 0 < r) (hs : 0 < s) :
    L.M m r ^ 2 * L.M n s ^ 2 - L.M n r ^ 2 * L.M m s ^ 2 = 0 := by
  have scale (u a : ℝ) (hu : 0 < u) (ha : 0 < a) :
      L.M u a = a * L.M u 1 := by
    simpa using L.scaleCovariant u a 1 hu ha one_pos
  rw [scale m r hm hr, scale n s hn hs, scale n r hn hr, scale m s hm hs]
  ring

/-- Zero or nonzero survives any positive row and column gain. -/
theorem recalibrated_minor (r s a b x y z w : ℝ) :
    (r*a*x)*(s*b*w) - (r*b*y)*(s*a*z) =
      r*s*a*b*(x*w-y*z) := by ring

/-- With a nonnegative variance assigned to each single source, their
quadrature prediction at the full source is at least the chosen singleton. -/
theorem four_lower_bound (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d) :
    c ≤ a+b+c+d := by linarith

/-- If the measured four-source law has zero spread and the measured
singleton has variance v, simultaneous absolute tolerances must sum to v or more. -/
theorem tolerance_floor {v a b c d e f : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (single : v-c ≤ e) (full : a+b+c+d ≤ f) : v ≤ e+f := by
  linarith

end OPH.RadialSurvey
