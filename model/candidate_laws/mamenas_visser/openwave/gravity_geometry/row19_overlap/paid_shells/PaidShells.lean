import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace MV.PaidShells

/-- Any nonnegative source counts, radial apertures, and positive units
preserve the nonpositive signed excess on these native prepared shells. -/
theorem spherical_excess_nonpositive {ι : Type*} (shells : Finset ι)
    (w e : ι → ℝ) (hw : ∀ i ∈ shells, 0 ≤ w i) (he : ∀ i ∈ shells, e i ≤ 0) :
    (∑ i ∈ shells, w i * e i) ≤ 0 :=
  Finset.sum_nonpos (fun i hi => mul_nonpos_of_nonneg_of_nonpos (hw i hi) (he i hi))

/-- The signed gas and stellar squared-speed baseline need not itself be
spherically distributed. Only the extra cold source uses the spherical law. -/
theorem cold_speed_ceiling {G r m vb2 v2 : ℝ} (hg : 0 < G) (hr : 0 < r)
    (hm : m ≤ 0) (velocity : v2 = vb2 + G * m / r) : v2 ≤ vb2 := by
  rw [velocity]
  have h := div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hg.le hm) hr.le
  linarith

theorem positive_observation_excludes {ceiling lower measured predicted : ℝ}
    (sep : ceiling < lower) (obs : lower ≤ measured) (model : predicted ≤ ceiling) :
    predicted < measured := lt_of_le_of_lt model (lt_of_lt_of_le sep obs)

theorem root_speed_ceiling {v b : ℝ} (hb : 0 ≤ b) (h : v^2 ≤ b^2) : v ≤ b := by
  by_contra! high
  nlinarith [sq_nonneg (v - b), mul_pos (sub_pos.mpr high) (show 0 < v+b by linarith)]

theorem positive_stack_ceiling {ι : Type*} (support : Finset ι)
    (w v b : ι → ℝ) (hw : ∀ i ∈ support, 0 ≤ w i)
    (h : ∀ i ∈ support, v i ≤ b i) :
    (∑ i ∈ support, w i * v i) ≤ ∑ i ∈ support, w i * b i :=
  Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi))

/-- Actual receiving energy and total approached material have the same sign. -/
theorem cold_sink_sign (x : ℝ) : (x/2 < 0) ↔ x<0 := by constructor <;> intro h <;> linarith

/-- Any static profile priced on the same initial dose and separation has
the same inter-arm difference after the two labels return. -/
theorem closed_static_profile {Q R : Type*} (price : Q → R → ℝ) (high low : Q)
    (a b : R) (same : a=b) :
    (price high b - price low b) - (price high a - price low a) = 0 := by simp [same]

assert_no_sorry spherical_excess_nonpositive
assert_no_sorry cold_speed_ceiling
assert_no_sorry positive_observation_excludes
assert_no_sorry root_speed_ceiling
assert_no_sorry positive_stack_ceiling
assert_no_sorry cold_sink_sign
assert_no_sorry closed_static_profile

end MV.PaidShells

