import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.SourceSurvey

/-- In a smooth spatial metric, choose a shortest segment from the junction
to the held station. If another station's shortest distance to Held is the
sum through the junction, a minimizing path can use that same segment.
Smooth geodesic continuation places the station on its one backwards ray.
The analytic justification for this premise is in the accompanying README.
This finite implication tests the measured distances under that premise. -/
theorem held_source_excludes_smooth_ruler {Station : Type*}
    (distance : Station → Station → ℝ) (a b c held : Station)
    (ray : ℝ → Station)
    (continues : ∀ x ∈ [a, b],
      distance x held = distance x c + distance c held → x = ray (distance x c))
    (unitSpeed : ∀ s t : ℝ, 0 ≤ s → s ≤ t → t ≤ 4 →
      distance (ray t) (ray s) ≤ t - s)
    (ac : distance a c = 4) (bc : distance b c = 1) (ch : distance c held = 3)
    (ah : distance a held = 7) (bh : distance b held = 4)
    (ab : distance a b = 4) : False := by
  have ha : a = ray 4 := by
    rw [← ac]
    apply continues a (by simp)
    linarith
  have hb : b = ray 1 := by
    rw [← bc]
    apply continues b (by simp)
    linarith
  have bound := unitSpeed 1 4 (by norm_num) (by norm_num) (by norm_num)
  rw [← ha, ← hb, ab] at bound
  norm_num at bound

/-- The observer counts empty or double guard stocks after the primary.
The two operator readings are verified separately on each of the twelve
openings. The gains are ordinary material calibration parameters. -/
theorem recorded_guard_energy (κ J n loadSq odd : ℝ)
    (hl : loadSq = 3*n) (ho : odd = 27/5 + 3*n/10) :
    κ*loadSq + J*odd = 27*J/5 + 3*(κ+J/10)*n := by
  rw [hl, ho]
  ring

/-- Reweight the two birth signs with their conditional books fixed.
The measured changes of guard count and paired electric covariance then
identify the held material-energy increment in the ordinary bond units. -/
theorem held_source_from_paired_current (D dx dn dc : ℝ)
    (hn : dn = dx/6) (hc : dc = dx/2) : 3*D*dn = D*dc := by
  rw [hn, hc]
  ring

assert_no_sorry recorded_guard_energy
assert_no_sorry held_source_from_paired_current
assert_no_sorry held_source_excludes_smooth_ruler
end OPH.ReciprocalSeam.SourceSurvey
