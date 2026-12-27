import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Util.AssertNoSorry

/-!
# A sign entropy with constant surveyed volume and area attains no ceiling

**What is read.** A detector reports one of two signs. In a cohort of preparations the share of
the first sign is `p`, and mixing two cohorts moves `p` along a line. The same observers survey a
volume `V` and a boundary area `A` by radar and find both constant along the mixtures.

**What is assumed.** The identification under test takes the entropy of the sign,
`signEntropy p = -p log p - (1 - p) log (1 - p)`, as the entropy of the fixed-volume premise and
the radar area as its area, with one gain `η` and one ceiling that depends on the volume alone.

**What follows.** The sign entropy has the slope `log (1 - p) - log p` (`entropy_slope`), which
is `-log m` at the odds `p/(1 - p) = m` (`ceiling_slope`) and is nonzero away from `p = 1/2`.
Stationarity at a saturated ceiling then demands a nonzero area rate, and the surveyed area has
none. This identification of the variables of the premise is contradictory
(`radar_ceiling_excluded`, `sign_entropy_ceiling_excluded`). The exclusion concerns this one
identification, and a different boundary reading on the same records lies outside the statement.
`common_gain_error` bounds from below the mismatch of one gain against two entropy tangents.
-/

open Filter
open scoped Topology

namespace OPH.EinsteinBranch.SignEntropyCeiling

/-- The entropy of a two-valued sign whose first value has the share `p`. -/
noncomputable def signEntropy (p : ℝ) : ℝ := -(p * Real.log p) - (1 - p) * Real.log (1 - p)

/-- At an interior share `0 < p < 1` the sign entropy has the slope `log (1 - p) - log p`. -/
theorem entropy_slope {p : ℝ} (hp : 0 < p) (hq : p < 1) :
    HasDerivAt signEntropy (Real.log (1-p) - Real.log p) p := by
  have h : HasDerivAt (fun t : ℝ => 1-t) (-1) p := by
    simpa using (hasDerivAt_const p (1 : ℝ)).sub (hasDerivAt_id p)
  have hp0 := ne_of_gt hp
  have hq0 : 1-p ≠ 0 := by linarith
  have l := Real.hasDerivAt_log hp0
  have r := (Real.hasDerivAt_log hq0).comp p h
  have work := (((hasDerivAt_id p).mul l).neg).sub (h.mul r)
  convert work using 1
  simp [id, hp0, hq0]
  ring

/-- At the odds `p/(1 - p) = m` the sign entropy has the slope `-log m`. The odds `m` arise when
one sign admits `m` equally weighted replies and the other sign admits one. -/
theorem ceiling_slope {m p : ℝ} (hp : 0 < p) (hq : p < 1)
    (ratio : p/(1-p) = m) :
    HasDerivAt signEntropy (-Real.log m) p := by
  have heq := congrArg Real.log ratio
  rw [Real.log_div (by positivity) (by linarith)] at heq
  convert entropy_slope hp hq using 1
  linarith

/-- With constant surveyed volume `V` and area `A`, the sign entropy at odds `m > 1` cannot be
the entropy of a saturated fixed-volume ceiling. The hypotheses `bound` and `saturated` are the
premise under this identification of its variables, and they are contradictory. -/
theorem radar_ceiling_excluded {m p : ℝ} (hm : 1 < m) (hp : 0 < p) (hq : p < 1)
    (ratio : p/(1-p) = m) (V A η : ℝ) (ceiling : ℝ → ℝ)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), signEntropy (t + p) + η*A ≤ ceiling V)
    (saturated : signEntropy p + η*A = ceiling V) : False := by
  have shift : HasDerivAt (fun t : ℝ => t+p) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).add_const p
  have hsAt : HasDerivAt signEntropy (-Real.log m) ((fun t : ℝ => t+p) 0) := by
    simpa using ceiling_slope hp hq ratio
  have hs : HasDerivAt (fun t => signEntropy (t+p)) (-Real.log m) 0 := by
    simpa [Function.comp_def] using hsAt.comp 0 shift
  have result := StationarityReadout.saturated_ceiling_on_fixed_volume_path
    (fun _ => V) (fun t => signEntropy (t+p)) (fun _ => A) ceiling η (-Real.log m) 0
    (Eventually.of_forall fun _ => rfl) bound (by simpa using saturated) hs (hasDerivAt_const 0 A)
  have pos := Real.log_pos hm
  linarith

/-- The same exclusion for every interior share other than one half: with constant surveyed
volume and area, a sign entropy at `p ≠ 1/2` cannot be the entropy of a saturated fixed-volume
ceiling. -/
theorem sign_entropy_ceiling_excluded {p : ℝ} (hp : 0 < p) (hq : p < 1) (hne : p ≠ 1/2)
    (V A η : ℝ) (ceiling : ℝ → ℝ)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), signEntropy (t + p) + η*A ≤ ceiling V)
    (saturated : signEntropy p + η*A = ceiling V) : False := by
  have shift : HasDerivAt (fun t : ℝ => t+p) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).add_const p
  have hsAt : HasDerivAt signEntropy (Real.log (1-p) - Real.log p) ((fun t : ℝ => t+p) 0) := by
    simpa using entropy_slope hp hq
  have hs : HasDerivAt (fun t => signEntropy (t+p)) (Real.log (1-p) - Real.log p) 0 := by
    simpa [Function.comp_def] using hsAt.comp 0 shift
  have result := StationarityReadout.saturated_ceiling_on_fixed_volume_path
    (fun _ => V) (fun t => signEntropy (t+p)) (fun _ => A) ceiling η
    (Real.log (1-p) - Real.log p) 0
    (Eventually.of_forall fun _ => rfl) bound (by simpa using saturated) hs (hasDerivAt_const 0 A)
  have hlog : Real.log (1-p) = Real.log p := by linarith
  have same : 1 - p = p :=
    Real.log_injOn_pos (Set.mem_Ioi.mpr (by linarith)) (Set.mem_Ioi.mpr hp) hlog
  exact hne (by linarith)

/-- One gain `η` cannot match two different entropy tangents `a` and `b`: it misses one of them
by at least half their difference. -/
theorem common_gain_error (η a b : ℝ) : |a - b| / 2 ≤ max |η - a| |η - b| := by
  have h := abs_sub_le a η b
  rw [abs_sub_comm a η] at h
  have ca := le_max_left |η - a| |η - b|
  have cb := le_max_right |η - a| |η - b|
  linarith

assert_no_sorry entropy_slope
assert_no_sorry ceiling_slope
assert_no_sorry radar_ceiling_excluded
assert_no_sorry sign_entropy_ceiling_excluded
assert_no_sorry common_gain_error

#print axioms entropy_slope
#print axioms ceiling_slope
#print axioms radar_ceiling_excluded
#print axioms sign_entropy_ceiling_excluded
#print axioms common_gain_error

end OPH.EinsteinBranch.SignEntropyCeiling
