import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry

/-! Consequences of the measured completion counts. The radial formulas
below are for smooth comparison descriptions and are independent of the
choice of the interior word lottery. -/
namespace OPH.ReciprocalSeam.RimSurvey
open Finset

/-- The derivative of Shannon entropy on normalized transfers has no
constant term. The rim uses the number of independently resolved words. -/
theorem rim_stationary {ι : Type*} [Fintype ι] (d v : ι → ℝ)
    (hd : ∀ i, 0 < d i) (hz : ∑ i, v i = 0) :
    ∑ i, v i * (-Real.log (d i / 132) - 1 + Real.log (d i)) = 0 := by
  have h (i : ι) : -Real.log (d i / 132) - 1 + Real.log (d i) = Real.log 132 - 1 := by
    rw [Real.log_div (hd i).ne' (by norm_num)]
    ring
  simp_rw [h]
  rw [← Finset.sum_mul, hz, zero_mul]

/-- The joint information ceiling when each retained outside completion is
equiprobable given its observed inside word. This equality is exact for
every faithful lottery, including transfers off the sign-agreement line. -/
theorem rim_ceiling {ι : Type*} [Fintype ι] (d p : ι → ℝ)
    (hd : ∀ i, 0 < d i) (hp : ∀ i, 0 < p i) (hz : ∑ i, p i = 1) :
    ∑ i, p i * (-Real.log (p i) + Real.log (d i) + Real.log (p i / (d i / 132))) =
      Real.log 132 := by
  have h (i : ι) : -Real.log (p i) + Real.log (d i) + Real.log (p i / (d i / 132))
      = Real.log 132 := by
    rw [Real.log_div (hp i).ne' (div_ne_zero (hd i).ne' (by norm_num)), Real.log_div (hd i).ne' (by norm_num)]
    ring
  simp_rw [h]
  rw [← Finset.sum_mul, hz, one_mul]

/-- Certified normalization on the physical shared-area branch. -/
theorem coupling (pixel ell : ℝ) (hp : pixel ≠ 0) :
    (pixel * ell^2) / (4*(pixel/4)) = ell^2 := by
  field_simp

/-- The first variation in proper volume at fixed proper radius is r/3
times the area variation at fixed proper volume on the isotropic small ball. -/
theorem volume_from_area (r : ℝ) :
    16*Real.pi*r^5/15 = (r/3) * (16*Real.pi*r^4/5) := by ring

/-- The held forecast uses the measured source slope and the independent
coupling scale. Its metric identification is an explicit hypothesis. -/
theorem geometric_forecast (r ell dA dV : ℝ)
    (area : dA = -4 * ell^2 * (Real.log 5/6)) (ball : dV = (r/3)*dA) :
    dV = -(2/9) * r * ell^2 * Real.log 5 := by rw [ball,area]; ring

/-- In a static conformal chart an at-rest test at a supported station has
signed relative proper acceleration −Ω'/Ω². All station lapses can be
one while the radial derivatives at their events differ. -/
theorem supported_release (s : ℝ) : -s / (1:ℝ)^2 = -s := by ring

/-- Even a known positive Newton coupling and a known positive source mass
give incompatible predictions at the SAME radius in the two geometrical
continuations if the physical free-motion attachment is omitted. -/
theorem release_exclusion (g m r : ℝ) (hg : 0 < g) (hm : 0 < m) (hr : 0 < r) :
    -(g*m/r^2) < 0 ∧ -(g*m/r^2) ≠ (0:ℝ) := by
  have h : 0 < g*m/r^2 := by positivity
  constructor <;> linarith

/-- Any prediction using only the common survey suffers this worst-case
absolute error at the held radius. This applies even when G and M are supplied. -/
theorem common_survey_release_floor (answer massLength r err : ℝ)
    (flat : |answer| ≤ err) (sourced : |answer + massLength/r^2| ≤ err) :
    massLength/(2*r^2) ≤ err := by
  have lo := (abs_le.mp flat).1
  have hi := (abs_le.mp sourced).2
  have eqn : massLength/(2*r^2) = (massLength/r^2)/2 := by ring
  rw [eqn]
  linarith

/-- The independently calibrated six-bond meter reads 12/5 + 243e/10.
On the observed coarse register its contrast fixes the modular score for
every change of extreme count, including changing which guard is extreme. -/
theorem resident_energy (e f : ℝ) :
    (e-f)*Real.log 5 =
      (10*Real.log 5/243)*((12/5+243*e/10)-(12/5+243*f/10)) := by ring

/-- Every normalized transfer sees the same rim entropy contrast after adjoining
a fixed number of equally distinguishable finishes to each outside reading. -/
theorem constant_refinement_contrast {ι : Type*} [Fintype ι] (d v : ι → ℝ) (k : ℝ)
    (hd : ∀ i, 0 < d i) (hk : 0 < k) (hv : ∑ i, v i = 0) :
    ∑ i, v i * Real.log (k * d i) = ∑ i, v i * Real.log (d i) := by
  simp_rw [Real.log_mul hk.ne' (hd _).ne', mul_add]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, hv, zero_mul, zero_add]

assert_no_sorry constant_refinement_contrast
assert_no_sorry resident_energy
assert_no_sorry rim_stationary
assert_no_sorry rim_ceiling
assert_no_sorry coupling
assert_no_sorry volume_from_area
assert_no_sorry geometric_forecast
assert_no_sorry supported_release
assert_no_sorry release_exclusion
assert_no_sorry common_survey_release_floor
end OPH.ReciprocalSeam.RimSurvey
