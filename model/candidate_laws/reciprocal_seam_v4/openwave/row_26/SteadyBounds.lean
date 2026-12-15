import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Right-sided entropy and integrated momentum tests for a prepared source.
The physical ceiling, regional calibration, stress identity and measurement
errors are premises. No clock or proper area is selected here. -/
namespace ReciprocalSeam.SteadyBounds

open Filter
open scoped Topology

/-- At an endpoint, saturation along the fixed-volume path implies an
upper bound on the right derivative, without any negative-dial launch. -/
theorem right_ceiling (volume entropy area cap : ℝ → ℝ) (η s a : ℝ)
    (fixed : ∀ᶠ t in 𝓝[>] (0 : ℝ), volume t = volume 0)
    (bound : ∀ᶠ t in 𝓝[>] (0 : ℝ), entropy t + η * area t ≤ cap (volume t))
    (sat : entropy 0 + η * area 0 = cap (volume 0))
    (hs : HasDerivWithinAt entropy s (Set.Ioi 0) 0)
    (ha : HasDerivWithinAt area a (Set.Ioi 0) 0) :
    s + η * a ≤ 0 := by
  have slope_limit := (hasDerivWithinAt_iff_tendsto_slope'
    (show (0 : ℝ) ∉ Set.Ioi 0 by simp)).mp (hs.add (ha.const_mul η))
  apply le_of_tendsto slope_limit
  filter_upwards [self_mem_nhdsWithin, fixed, bound] with t ht hv hb
  rw [slope_def_field]
  have ht' : 0 < t := ht
  apply div_nonpos_of_nonpos_of_nonneg _ (sub_nonneg.mpr ht'.le)
  exact sub_nonpos.mpr (hb.trans_eq ((congrArg cap hv).trans sat.symm))

/-- A one-sided residual suffices for the lower bound on one curvature
contraction. All slopes refer to a single calibrated variation. -/
theorem right_lower_bound (k s a η C G eb es ea : ℝ)
    (gain : 0 ≤ η) (source : k - eb ≤ s) (upper : s + η * a ≤ es)
    (geometry : |a + C * G| ≤ ea) :
    k - eb - es - η * ea ≤ η * C * G := by
  have weighted := mul_le_mul_of_nonneg_left (abs_le.mp geometry).1 gain
  linarith

theorem positive (k s a η C G eb es ea : ℝ)
    (gain : 0 < η) (kernel : 0 < C)
    (source : k - eb ≤ s) (upper : s + η * a ≤ es)
    (geometry : |a + C * G| ≤ ea) (margin : eb + es + η * ea < k) :
    0 < G := by
  have lower := right_lower_bound k s a η C G eb es ea gain.le source upper geometry
  exact pos_of_mul_pos_right (show 0 < η * C * G by linarith) (mul_pos gain kernel).le

/-- The moment change equals the energy-time in the ball plus the exterior
integral of w(u-Prr) plus the weighted spacetime trace, up to a residual.
Input alpha is a lower bound on mean retention after allowing reading error.
The trace is signed with metric (-+++). -/
theorem integrated_trace (R D E α start finish inside outside trace eM eI : ℝ)
    (lo : -(R * E) ≤ start) (hi : finish ≤ R * E)
    (moment : |(finish - start) - (inside + outside + trace)| ≤ eM)
    (retention : α * D * E - eI ≤ inside) (pressure : 0 ≤ outside) :
    (α * D - 2 * R) * E - eM - eI ≤ -trace := by
  have lower := (abs_le.mp moment).1
  linarith

/-- For a traceless isolated preparation even a finite measurement can
exclude a sustained energy fraction. -/
theorem traceless_limit (R D E α eM eI : ℝ)
    (bound : (α * D - 2 * R) * E - eM - eI ≤ -(0 : ℝ)) :
    α * D * E ≤ 2 * R * E + eM + eI := by
  linarith

theorem four_radii (R E trace : ℝ)
    (bound : ((4/5) * (4 * R) - 2 * R) * E - 0 - 0 ≤ -trace) :
    (3/10) * (4 * R) * E ≤ -trace := by
  linarith

assert_no_sorry right_ceiling
assert_no_sorry right_lower_bound
assert_no_sorry positive
assert_no_sorry integrated_trace
assert_no_sorry traceless_limit
assert_no_sorry four_radii

end ReciprocalSeam.SteadyBounds
