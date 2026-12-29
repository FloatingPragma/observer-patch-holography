import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional algebra on a single centre's radar times and sky bearings. -/
namespace OPH.RadarTracers

/-- n,m denote squared lapse ratios at two markers. Each radial tracer has
its own positive energy; the speed deficit 1-v² is proportional to n. -/
theorem two_radial (n m A B u₁ u₂ v₁ v₂ : ℝ)
    (h₁ : u₁=A*n) (h₂ : u₂=A*m) (h₃ : v₁=B*n) (h₄ : v₂=B*m) :
    u₁*v₂ = u₂*v₁ := by rw [h₁,h₂,h₃,h₄]; ring

/-- The timelike normalization with conserved energy and angular momentum.
f=N², C²=k, A n=f/E², and j=L/E. -/
theorem tracer_read (f k E j n A v w : ℝ) (energy : f=E^2*(1-v^2-k*w^2))
    (nz : E ≠ 0) (radial : A*n=f/E^2) (bearing : j=k*w) :
    1-v^2=A*n+j*w := by
  rw [radial, energy, bearing]
  field_simp [nz]
  ring

/-- Two linearly independent observations determine both constants. -/
theorem two_rows (n₁ n₂ w₁ w₂ z₁ z₂ A j : ℝ)
    (one : z₁=A*n₁+j*w₁) (two : z₂=A*n₂+j*w₂) (det : n₁*w₂-n₂*w₁ ≠ 0) :
    (z₁*w₂-z₂*w₁)/(n₁*w₂-n₂*w₁) = A ∧
    (n₁*z₂-n₂*z₁)/(n₁*w₂-n₂*w₁) = j := by
  constructor <;> apply (div_eq_iff det).mpr <;> rw [one,two] <;> ring

/-- Withhold the third radial speed. The cross-multiplied comparison contains
only source-independent radar and angular readings. -/
theorem held_row (n₁ n₂ n₃ w₁ w₂ w₃ z₁ z₂ z₃ A j : ℝ)
    (one : z₁=A*n₁+j*w₁) (two : z₂=A*n₂+j*w₂) (three : z₃=A*n₃+j*w₃) :
    (n₁*w₂-n₂*w₁)*z₃=(z₁*w₂-z₂*w₁)*n₃+(n₁*z₂-n₂*z₁)*w₃ := by
  rw [one,two,three]; ring

/-- Positive squared optical radii k₁,k₂ make a nonzero-angular-momentum
tracer singular exactly when normalized squared areal radii n₁*k₁ and n₂*k₂
agree. The polynomial equality also holds if the tracer is radial. -/
theorem determinant_areas (n₁ n₂ k₁ k₂ w₁ w₂ j : ℝ)
    (one : k₁*w₁=j) (two : k₂*w₂=j) :
    (n₁*w₂-n₂*w₁)*k₁*k₂ = j*(n₁*k₁-n₂*k₂) := by
  linear_combination n₁*k₁*two - n₂*k₂*one

/-- The signed bearing rate recovers the squared optical radius at any point
reached by the same tracer once its constant j has been determined. -/
theorem optical_radius (j k w : ℝ) (seen : j=k*w) (nonzero : w≠0) :
    j/w=k := (div_eq_iff nonzero).mpr seen

/-- A second tracer at the same two markers supplies a genuinely independent
bearing check. Each tracer has its own signed angular constant. -/
theorem bearing_transfer (k₁ k₂ u₁ u₂ v₁ v₂ : ℝ) (positive : k₁ ≠ 0)
    (first : k₁*u₁=k₂*u₂) (second : k₁*v₁=k₂*v₂) : u₁*v₂=u₂*v₁ := by
  apply (mul_right_inj' positive).mp
  linear_combination v₂*first - u₂*second

assert_no_sorry bearing_transfer
assert_no_sorry two_radial
assert_no_sorry tracer_read
assert_no_sorry two_rows
assert_no_sorry held_row
assert_no_sorry determinant_areas
assert_no_sorry optical_radius
end OPH.RadarTracers
