import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.DarkSector

namespace MamenasVisser.BoundaryStationarity

/-- The two independently calibrated external spin readers respond to the
    probability of the fourth coarse outcome. Constants cancel on a transfer. -/
theorem optical_completion_change
    (k q₀ q₁ r₀ r₁ base : ℝ) (hk : k ≠ 0)
    (h₀ : r₀ = k*q₀) (h₁ : r₁ = k*q₁) :
    (base + Real.log 3*q₁) - (base + Real.log 3*q₀) =
      (Real.log 3/k)*(r₁-r₀) := by
  rw [h₀,h₁]
  field_simp
  ring

/-- An independently measured external aperture supplies the stationarity
    term when calibrated to the separately counted completion observable. -/
theorem independent_aperture_stationarity (s q j k : ℝ) (hk : k ≠ 0)
    (ceiling : s + Real.log 3*q = 0) (reader : j = k*q) :
    s + Real.log 3/k*j = 0 := by
  rw [reader]
  have eq : Real.log 3 / k * (k * q) = Real.log 3 * q := by
    field_simp [hk]
  rwa [eq]

/-- All common icosahedral illumination directions, averaged at two
    orthogonal residents. m₁, m₂ and c are the two second moments and their
    fourth mixed moment, respectively. -/
theorem angular_mark_rate (m₁ m₂ c : ℝ) (a : m₁ = 1/3) (b : m₂ = 1/3)
    (d : c = 1/15) : (1-m₁-m₂+c)/4 = 1/10 := by
  rw [a,b,d]
  norm_num

theorem positive_entropy_forbids_constant_area (η : ℝ) :
    Real.log 3/3 + η*0 ≠ 0 := by
  have h : 0 < Real.log (3:ℝ) := Real.log_pos (by norm_num)
  rw [mul_zero,add_zero]
  exact ne_of_gt (div_pos h (by norm_num))

/-- Tetrahedral squared-volume determinant from the six reported distances. -/
def gramDet (a b c x y z : ℚ) : ℚ :=
  a*b*c + 2*x*y*z - a*z^2 - b*y^2 - c*x^2

/-- Stations 0,1,4,5 in the measured link units. -/
theorem cap_gram_witness :
  gramDet 1 ((9/4)^2) 1 ((1+(9/4:ℚ)^2-(9/4:ℚ)^2)/2)
    ((1+1-1)/2) (((9/4:ℚ)^2+1-(5/4:ℚ)^2)/2) = -(25/64) := by
  norm_num [gramDet]

end MamenasVisser.BoundaryStationarity

assert_no_sorry MamenasVisser.BoundaryStationarity.optical_completion_change
assert_no_sorry MamenasVisser.BoundaryStationarity.independent_aperture_stationarity
assert_no_sorry MamenasVisser.BoundaryStationarity.angular_mark_rate
assert_no_sorry MamenasVisser.BoundaryStationarity.positive_entropy_forbids_constant_area
assert_no_sorry MamenasVisser.BoundaryStationarity.cap_gram_witness
assert_no_sorry OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
assert_no_sorry OPH.EinsteinBranch.inward_acceleration_of_extra_mass
