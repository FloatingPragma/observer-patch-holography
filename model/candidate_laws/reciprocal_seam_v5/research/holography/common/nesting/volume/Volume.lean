import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! At fixed proper radius let v be the volume response and A the reference area.
Matched-volume area is a = v' - A'/A * v. The normalized volume deficit D = -v/A
then has slope -a/A, with no small-radius approximation. -/

namespace V5Common.Nested.Volume

open Set

theorem normalized {v A : ℝ → ℝ} {x w h a : ℝ}
    (hv : HasDerivAt v w x) (hA : HasDerivAt A h x) (pos : 0 < A x)
    (area : a = w - h / A x * v x) :
    HasDerivAt (fun r => -v r / A r) (-a / A x) x := by
  convert hv.neg.div hA pos.ne' using 1
  rw [area, Pi.neg_apply]
  field_simp
  ring

theorem derivative_lower {x A a s g e c : ℝ}
    (hx : 0 < x) (hA : 0 < A) (hg : 0 < g)
    (source : c*g*A ≤ x*(s-e)) (stationary : |s+g*a| ≤ e) :
    c/x ≤ -a/A := by
  rw [div_le_div_iff₀ hx hA]
  apply le_of_mul_le_mul_left _ hg
  nlinarith only [source, mul_le_mul_of_nonneg_left (abs_le.mp stationary).2 hx.le]

/-- One derivative bound throughout the shell gives a prediction at two proper
radii. Only the two endpoint volumes are needed in the predicted comparison. -/
theorem volume_test {D d : ℝ → ℝ} {r t c : ℝ} (hr : 0 < r) (ht : r < t)
    (read : ∀ z ∈ Icc r t, HasDerivAt D (d z) z)
    (bound : ∀ z ∈ Ioo r t, c/z ≤ d z) :
    c*(Real.log t - Real.log r) ≤ D t - D r := by
  have hh : ∀ z ∈ Icc r t,
      HasDerivAt (fun u => D u - c*Real.log u) (d z - c/z) z := by
    intro z hz
    have hpos := hr.trans_le hz.1
    simpa [div_eq_mul_inv] using
      (read z hz).sub ((Real.hasDerivAt_log hpos.ne').const_mul c)
  have mono := monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc r t)
    (fun z hz => (hh z hz).continuousAt.continuousWithinAt)
    (fun z hz => (hh z (interior_subset hz)).hasDerivWithinAt)
    (by
      intro z hz
      rw [interior_Icc] at hz
      exact sub_nonneg.mpr (bound z hz))
  have test := mono (left_mem_Icc.mpr ht.le) (right_mem_Icc.mpr ht.le) ht.le
  dsimp at test
  linarith

theorem blind {r t c u v : ℝ} (hr : 0 < r) (ht : r < t)
    (hc : 0 < c) (same : v = u)
    (test : c*(Real.log t - Real.log r) ≤ v - u) : False := by
  have h := mul_pos hc (sub_pos.mpr (Real.log_lt_log hr ht))
  linarith

assert_no_sorry normalized
assert_no_sorry derivative_lower
assert_no_sorry volume_test
assert_no_sorry blind
end V5Common.Nested.Volume
