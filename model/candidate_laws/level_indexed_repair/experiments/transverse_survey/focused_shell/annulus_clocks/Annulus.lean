import Mathlib.Tactic

/-! Dimensionless observer comparisons conditional on the round static exterior.
    The spatial survey, the proper clocks and the free-fall identification are
    independent physical premises. -/
namespace OPH.AnnulusClock

/-- The square of the proper-length integrand is increasing in compactness
    at every shell position outside the static horizon. -/
theorem integrand_compactness {u x y : ℝ} (hu : 0 < u) (hxy : x ≤ y)
    (hy : y < u) : u / (u - x) ≤ u / (u - y) := by
  apply (div_le_div_iff₀ (by linarith) (by linarith)).mpr
  nlinarith [mul_nonneg hu.le (sub_nonneg.mpr hxy)]

/-- On an outward step the same squared integrand decreases. Together
    with sqrt monotonicity this justifies the endpoint rectangles. -/
theorem integrand_position {u v x : ℝ} (hx : 0 ≤ x) (hu : x < u) (huv : u ≤ v) :
    v / (v - x) ≤ u / (u - x) := by
  apply (div_le_div_iff₀ (by linarith) (by linarith)).mpr
  nlinarith [mul_nonneg hx (sub_nonneg.mpr huv)]

/-- The radial balance fixes the outer-to-inner lapse ratio from the
    positive compactness measured by the spatial survey. -/
theorem positive_lapse {k x q : ℝ} (hk : 1 < k) (hx : 0 < x) (hs : x < 1)
    (hq : 0 < q) (h : q ^ 2 * (1 - x) = 1 - x / k) : 1 < q := by
  have hk0 : 0 < k := by linarith
  have hdiv : x / k < x := (div_lt_iff₀ hk0).mpr (by nlinarith)
  by_contra! h1
  have hsq : q ^ 2 ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr h1) (by linarith : 0 ≤ 1 + q)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hsq) (sub_nonneg.mpr hs.le)]

/-- Independently measured resting-clock ratio and radius ratio give an
    algebraic cross-check of the spatial compactness. -/
theorem clock_compactness {k x q : ℝ} (hk : 1 < k) (hq : 1 ≤ q)
    (h : q ^ 2 * (1 - x) = 1 - x / k) :
    x = (q ^ 2 - 1) / (q ^ 2 - 1 / k) := by
  have hk0 : 0 < k := by linarith
  have hi : 1 / k < 1 := (div_lt_iff₀ hk0).mpr (by linarith)
  have hd : 0 < q ^ 2 - 1 / k := by nlinarith [sq_nonneg (q - 1)]
  apply (eq_div_iff hd.ne').mpr
  linear_combination -h

/-- For two fixed fractional drops in the same vacuum exterior, the squared
    fall duration divided by the cubed launch radius is common to both. -/
theorem finite_fall_ratio {k r t₁ t₂ c : ℝ} (ht : t₁ ≠ 0)
    (h₁ : t₁ ^ 2 = c * r ^ 3) (h₂ : t₂ ^ 2 = c * (k*r) ^ 3) :
    (t₂ / t₁) ^ 2 = k ^ 3 := by
  rw [div_pow]
  apply (div_eq_iff (pow_ne_zero _ ht)).mpr
  rw [h₂, h₁]
  ring

end OPH.AnnulusClock
