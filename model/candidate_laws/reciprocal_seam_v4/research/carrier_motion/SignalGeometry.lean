import Geometry.ObserverRestSpace
import Mathlib.Util.AssertNoSorry

/-! Attach the signed timing comparison to the OPH Lorentz module.
Independent releases and the terminal clock calibration are separate premises.
These frames label the inferred responses, without a spacetime clock claim. -/

namespace ReciprocalSeamV4.SignalGeometry
open OPH.C1Lorentz

noncomputable section

/-- m is the tap success probability, v the three measured contrasts. -/
structure Interior where
  m : ℝ
  pos : 0 < m
  v : Spatial
  inside : spatialNormSq v < 1

def raw (p : Interior) : Herm2 := p.m • ((1 : ℝ), p.v)

/-- The coefficient recovered from either clock by the timing inverse. -/
def other (p q : Interior) : ℝ :=
  p.m*q.m*(1-spatialDot p.v q.v)/2

theorem timing (p q : Interior) : lorentzB (raw p) (raw q) = 2*other p q := by
  rw [raw, raw, lorentzB_smul_left, lorentzB_smul_right]
  simp only [lorentzB, other]
  ring

theorem selfPositive (p : Interior) : 0 < other p p := by
  have h : 0 < 1 - spatialDot p.v p.v := by
    simpa [spatialNormSq, spatialDot, pow_two] using sub_pos.mpr p.inside
  exact div_pos (mul_pos (mul_pos p.pos p.pos) h) (by norm_num)

def unit (p : Interior) : ℝ := Real.sqrt (2*other p p)

theorem unitPositive (p : Interior) : 0 < unit p :=
  Real.sqrt_pos.mpr (mul_pos (by norm_num) (selfPositive p))

theorem unitSquared (p : Interior) : unit p ^ 2 = 2*other p p :=
  Real.sq_sqrt (le_of_lt (mul_pos (by norm_num) (selfPositive p)))

def frame (p : Interior) : FrameHyperboloid := by
  refine ⟨(unit p)⁻¹ • raw p, ?_, ?_⟩
  · rw [← lorentzB_self, lorentzB_smul_left, lorentzB_smul_right,
      timing, ← unitSquared]
    have nonzero := (unitPositive p).ne'
    field_simp
  · change 0 < (unit p)⁻¹ * (p.m * 1)
    exact mul_pos (inv_pos.mpr (unitPositive p)) (mul_pos p.pos one_pos)

/-- Purely from the three clock exposures ij, ii and jj. -/
def comparison (p q : Interior) : ℝ :=
  other p q / Real.sqrt (other p p * other q q)

theorem comparisonIsPairing (p q : Interior) :
    comparison p q = lorentzB (frame p).val (frame q).val := by
  have hu : unit p * unit q = 2 * Real.sqrt (other p p * other q q) := by
    rw [unit, unit, ← Real.sqrt_mul (mul_pos (by norm_num) (selfPositive p)).le,
      show 2 * other p p * (2 * other q q) = (2:ℝ)^2 * (other p p * other q q) by ring,
      Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 2)]
  unfold comparison
  change _ = lorentzB ((unit p)⁻¹ • raw p) ((unit q)⁻¹ • raw q)
  rw [lorentzB_smul_left, lorentzB_smul_right, timing, ← mul_assoc,
    ← mul_inv, hu]
  rw [mul_inv, div_eq_mul_inv]
  ring

/-- Compare a mark with a pure pilot, expressed as an OPH celestial ray. -/
theorem angular (p : Interior) (n : CelestialSphere) :
    lorentzB (raw p) (celestialRepresentative
      (futureNullRayEquivCelestial (celestialToRay n))).val =
      p.m * (1 - spatialDot p.v n.val) := by
  change lorentzB (raw p) (celestialRepresentative
      (rayToCelestial (celestialToRay n))).val = _
  rw [rayToCelestial_celestialToRay, raw, lorentzB_smul_left]
  simp [celestialRepresentative, lorentzB]

/-- The same orthogonal projection as in Geometry.SpatialReadbackSoldering. -/
def direction (o p : Interior) : RestSpace (frame o) := by
  refine ⟨(frame p).val + (-comparison o p) • (frame o).val, ?_⟩
  change lorentzB (frame o).val
    ((frame p).val + (-comparison o p) • (frame o).val) = 0
  rw [lorentzB_add_right, lorentzB_smul_right, lorentzB_self, (frame o).property.1,
    comparisonIsPairing]
  ring

/-- All directions and their mutual angles at a chosen reference can be
read from timing ratios. At coincidence the projected vector vanishes. -/
theorem localGram (o p q : Interior) :
    restMetric (frame o) (direction o p) (direction o q) =
      comparison o p * comparison o q - comparison p q := by
  change -lorentzB ((frame p).val + (-comparison o p) • (frame o).val)
    ((frame q).val + (-comparison o q) • (frame o).val) = _
  rw [lorentzB_add_left, lorentzB_add_right, lorentzB_smul_right,
    lorentzB_smul_left, lorentzB_add_right, lorentzB_smul_right,
    lorentzB_self, (frame o).property.1, lorentzB_symm (frame p).val (frame o).val]
  simp only [comparisonIsPairing]
  ring

theorem radius (o p : Interior) :
    restMetric (frame o) (direction o p) (direction o p) = comparison o p ^ 2 - 1 := by
  rw [localGram, comparisonIsPairing p p, lorentzB_self, (frame p).property.1, pow_two]

theorem dimensionAndSign (o p : Interior) (h : direction o p ≠ 0) :
    Module.finrank ℝ (RestSpace (frame o)) = 3 ∧ 0 < comparison o p ^ 2 - 1 :=
  ⟨finrank_restSpace (frame o), (radius o p) ▸ restMetric_pos (frame o) h⟩

assert_no_sorry timing
assert_no_sorry selfPositive
assert_no_sorry frame
assert_no_sorry comparisonIsPairing
assert_no_sorry angular
assert_no_sorry localGram
assert_no_sorry radius
assert_no_sorry dimensionAndSign

end
end ReciprocalSeamV4.SignalGeometry
