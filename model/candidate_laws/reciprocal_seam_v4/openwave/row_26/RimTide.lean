import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar implications for the inward depth comparison at a spherical rim.
The clock calibration, static geometry, differential estimate supplying
the quadratic envelope, Einstein equation and stress bounds are separate
hypotheses. Depth and curvature use the changed rim radius R.
-/

namespace ReciprocalSeam.RimTide

/-- At depth x = 2δ/a, even a weak lapse floor limits the curvature cap. -/
theorem required_cap (a δ K x f : ℝ) (ha : 0 < a) (hd : 0 < δ)
    (depth : x = 2 * δ / a) (floor : 1 - δ ≤ f)
    (upper : f ≤ 1 - a * x + K * x ^ 2 / 2) :
    a ^ 2 ≤ 2 * δ * K := by
  have ax : a * x = 2 * δ := by rw [depth, mul_div_cancel₀ _ ha.ne']
  have sq : (a * x) ^ 2 = (2 * δ) ^ 2 := congrArg (· ^ 2) ax
  have gap : 2 * δ ≤ K * x ^ 2 := by linarith only [floor, upper, ax]
  apply le_of_mul_le_mul_left _ (show 0 < 2 * δ by linarith only [hd])
  linarith only [mul_le_mul_of_nonneg_left gap (sq_nonneg a),
    congrArg (fun t : ℝ => K * t) sq]

/-- Strict floor at the same depth contradicts K = a²/(2δ). -/
theorem floor_excludes (a δ x f : ℝ) (ha : 0 < a) (hd : 0 < δ)
    (depth : x = 2 * δ / a) (floor : 1 - δ < f)
    (upper : f ≤ 1 - a * x + a ^ 2 / (2 * δ) * x ^ 2 / 2) :
    False := by
  have ax : a * x = 2 * δ := by rw [depth, mul_div_cancel₀ _ ha.ne']
  have eq : a ^ 2 / (2 * δ) * x ^ 2 = 2 * δ := by
    rw [div_mul_eq_mul_div, ← mul_pow, ax]
    apply (div_eq_iff (by linarith only [hd] : 2 * δ ≠ 0)).mpr
    ring
  linarith only [floor, upper, ax, eq]

/-- At any witness with decreasing lapse, h = 2 R (dr/dℓ) / r ≥ 0.
Here curvature is R² Ric(n,n) and f is the lapse divided by its rim value. -/
theorem ricci_lower (f slope second h curvature K : ℝ) (positive : 0 < f)
    (ceiling : f ≤ 1) (down : slope < 0) (radial : 0 ≤ h)
    (identity : curvature * f = second - h * slope) (witness : K < second)
    (hk : 0 ≤ K) : K < curvature := by
  apply lt_of_mul_lt_mul_right _ positive.le
  linarith only [mul_le_mul_of_nonneg_left ceiling hk, identity, witness,
    mul_nonpos_of_nonneg_of_nonpos radial down.le]

/-- Numerical margins for D=2²⁰ matched intervals and a=0.006508. -/
theorem margins :
    2 * (1 / (1048577 : ℝ)) / (6508 / 1000000) < 294 / 1000000 ∧
    (6508 / (1000000 : ℝ)) ^ 2 / (2 * (1 / 1048577)) > 222 / 10 := by
  norm_num

/-- Let u = GM/R and ratio = ρ/(3M/(4πR³)). The stress bound is
supplied by the static Einstein relation with principal pressures ≤ ρ. -/
theorem density (curvature u ratio : ℝ) (strong : 222 / 10 < curvature)
    (weak : u < 171 / 10000) (nonneg : 0 ≤ ratio)
    (stress : curvature ≤ 12 * u * ratio) : 108 < ratio := by
  linarith only [strong, stress, mul_le_mul_of_nonneg_right weak.le nonneg]

assert_no_sorry required_cap
assert_no_sorry floor_excludes
assert_no_sorry ricci_lower
assert_no_sorry margins
assert_no_sorry density

end ReciprocalSeam.RimTide
