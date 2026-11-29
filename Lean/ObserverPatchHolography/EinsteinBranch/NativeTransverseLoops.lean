import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A sufficient added regional query for the smooth metric-completion example.
The circle-length identity is derived analytically from that supplied metric.
The finite scalar inversion and error propagation are checked here. -/

namespace OPH.EinsteinBranch.NativeTransverseLoops

theorem anisotropy_from_squared_loops (first second common factor base signed : ℝ)
    (hf : factor ≠ 0)
    (hfirst : first = common + factor * (base + signed))
    (hsecond : second = common + factor * (base - signed)) :
    (first - second) / (2 * factor) = signed := by
  rw [hfirst, hsecond]
  field_simp
  ring

/-- Timing and ranging errors enter through their carried squared-loop bounds. -/
theorem squared_loop_error (first second measuredFirst measuredSecond factor signed
    firstError secondError : ℝ) (hf : 0 < factor)
    (htrue : first - second = 2 * factor * signed)
    (hfirst : |measuredFirst - first| ≤ firstError)
    (hsecond : |measuredSecond - second| ≤ secondError) :
    |(measuredFirst - measuredSecond) / (2 * factor) - signed| ≤
      (firstError + secondError) / (2 * factor) := by
  have hden : 0 < 2 * factor := by linarith
  have identity : (measuredFirst - measuredSecond) / (2 * factor) - signed =
      ((measuredFirst - first) - (measuredSecond - second)) / (2 * factor) := by
    field_simp
    nlinarith
  rw [identity, abs_div, abs_of_pos hden]
  apply div_le_div_of_nonneg_right _ hden.le
  calc
    _ ≤ |measuredFirst - first| + |measuredSecond - second| := abs_sub _ _
    _ ≤ firstError + secondError := add_le_add hfirst hsecond

/-- Indistinguishable admitted records leave a lower bound on the worst
curvature error, for every decoder of those records. -/
theorem same_record_error_floor {R : Type*} (record₀ record₁ : R)
    (same : record₀ = record₁) (decode : R → ℝ) (curvature₀ curvature₁ error : ℝ)
    (h₀ : |curvature₀ - decode record₀| ≤ error)
    (h₁ : |curvature₁ - decode record₁| ≤ error) :
    |curvature₀ - curvature₁| ≤ 2 * error := by
  rw [same] at h₀
  calc
    _ ≤ |curvature₀ - decode record₁| + |decode record₁ - curvature₁| :=
      abs_sub_le _ _ _
    _ = |curvature₀ - decode record₁| + |curvature₁ - decode record₁| := by
      rw [abs_sub_comm (decode record₁) curvature₁]
    _ ≤ error + error := add_le_add h₀ h₁
    _ = 2 * error := by ring

/-- A geometric contraction recovered from the extra query supplies the
area estimate with its curvature uncertainty and independent geometric remainder. -/
theorem area_error_from_curvature (coefficient actualCurvature measuredCurvature
    remainder curvatureError areaError : ℝ)
    (hc : 0 ≤ coefficient)
    (hcurvature : |measuredCurvature - actualCurvature| ≤ curvatureError)
    (harea : |remainder| ≤ areaError) :
    |(-coefficient * measuredCurvature) -
      (-coefficient * actualCurvature + remainder)| ≤
      coefficient * curvatureError + areaError := by
  have identity : (-coefficient * measuredCurvature) -
      (-coefficient * actualCurvature + remainder) =
      -coefficient * (measuredCurvature - actualCurvature) - remainder := by ring
  rw [identity]
  calc
    _ ≤ |-coefficient * (measuredCurvature - actualCurvature)| + |remainder| :=
      abs_sub _ _
    _ = coefficient * |measuredCurvature - actualCurvature| + |remainder| := by
      rw [abs_mul, abs_neg, abs_of_nonneg hc]
    _ ≤ coefficient * curvatureError + areaError :=
      add_le_add (mul_le_mul_of_nonneg_left hcurvature hc) harea

assert_no_sorry anisotropy_from_squared_loops
assert_no_sorry squared_loop_error
assert_no_sorry same_record_error_floor
assert_no_sorry area_error_from_curvature
#print axioms anisotropy_from_squared_loops
#print axioms squared_loop_error
#print axioms same_record_error_floor
#print axioms area_error_from_curvature

end OPH.EinsteinBranch.NativeTransverseLoops
