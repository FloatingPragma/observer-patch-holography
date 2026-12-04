import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Artanh
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Tactic

namespace OPH.ReciprocalSeam.WaistSeries

private theorem tanh_add_ratio (x d : ℝ) :
    Real.tanh (x + d) =
      (Real.tanh x + Real.tanh d) / (1 + Real.tanh x * Real.tanh d) := by
  have hContrast :
      Real.cosh x * Real.cosh d + Real.sinh x * Real.sinh d ≠ 0 := by
    rw [← Real.cosh_add]
    exact (Real.cosh_pos (x + d)).ne'
  simp only [Real.tanh_eq_sinh_div_cosh, Real.sinh_add, Real.cosh_add]
  field_simp [(Real.cosh_pos x).ne', (Real.cosh_pos d).ne', hContrast]

/-- On the positive static diamond branch, equal proper clock steps give
strictly decreasing increases in the radius measured in horizon units.
The first normalized duration can start at any nonnegative offset. -/
theorem waist_radius_strictly_concave_at_equal_steps {start step : ℝ}
    (hStart : 0 ≤ start) (hStep : 0 < step) :
    Real.tanh (start + step + step) - Real.tanh (start + step) <
      Real.tanh (start + step) - Real.tanh start := by
  let x := Real.tanh start
  let y := Real.tanh (start + step)
  let q := Real.tanh step
  have hx : 0 ≤ x := by
    rw [show x = Real.tanh start from rfl, Real.tanh_eq_sinh_div_cosh]
    exact div_nonneg (Real.sinh_nonneg_iff.mpr hStart) (Real.cosh_pos _).le
  have hq : 0 < q := by
    rw [show q = Real.tanh step from rfl, Real.tanh_eq_sinh_div_cosh]
    exact div_pos (Real.sinh_pos_iff.mpr hStep) (Real.cosh_pos _)
  have hx1 : x < 1 := Real.tanh_lt_one _
  have hy1 : y < 1 := Real.tanh_lt_one _
  have hDenX : 0 < 1 + x * q := by positivity
  have hX : y - x = q * (1 - x ^ 2) / (1 + x * q) := by
    change Real.tanh (start + step) - x = _
    rw [tanh_add_ratio]
    change (x + q) / (1 + x * q) - x = _
    field_simp [hDenX.ne']
    ring
  have hN : 0 < 1 - x ^ 2 := by nlinarith [mul_pos (sub_pos.mpr hx1) (show 0 < 1 + x by positivity)]
  have hxy : x < y := sub_pos.mp (hX ▸ div_pos (mul_pos hq hN) hDenX)
  have hy : 0 < y := lt_of_le_of_lt hx hxy
  have hDenY : 0 < 1 + y * q := by positivity
  have hY : Real.tanh (start + step + step) - y = q * (1 - y ^ 2) / (1 + y * q) := by
    rw [tanh_add_ratio]
    change (y + q) / (1 + y * q) - y = _
    field_simp [hDenY.ne']
    ring
  have hNY : 0 < q * (1 - y ^ 2) := by
    apply mul_pos hq
    nlinarith [mul_pos (sub_pos.mpr hy1) (show 0 < 1 + y by positivity)]
  have hDen : 1 + x * q < 1 + y * q := by gcongr
  have hNum : q * (1 - y ^ 2) < q * (1 - x ^ 2) := by
    apply mul_lt_mul_of_pos_left _ hq
    nlinarith [mul_pos (sub_pos.mpr hxy) (show 0 < y + x by positivity)]
  change Real.tanh (start + step + step) - y < y - x
  rw [hX, hY]
  exact (div_lt_div_of_pos_left hNY hDenX hDen).trans (div_lt_div_of_pos_right hNum hDenX)

/-- This integer-friendly witness decides the opposite curvature of the
area proxy under a constant area calibration. The count itself is exact. -/
theorem sqrt_counts_convex {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hWitness : 4 * b - a - c < 0 ∨ (4 * b - a - c) ^ 2 < 4 * a * c) :
    2 * Real.sqrt b < Real.sqrt a + Real.sqrt c := by
  by_contra! h
  have hGap : 2 * Real.sqrt a * Real.sqrt c ≤ 4 * b - a - c := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ 2 * Real.sqrt b + (Real.sqrt a + Real.sqrt c) by positivity),
      Real.sq_sqrt ha, Real.sq_sqrt hb, Real.sq_sqrt hc]
  rcases hWitness with hNegative | hSquared
  · linarith [show 0 ≤ 2 * Real.sqrt a * Real.sqrt c by positivity]
  · have hSquare := mul_self_le_mul_self
      (show 0 ≤ 2 * Real.sqrt a * Real.sqrt c by positivity) hGap
    have hProduct : (Real.sqrt a * Real.sqrt c) ^ 2 = a * c := by
      rw [mul_pow, Real.sq_sqrt ha, Real.sq_sqrt hc]
    nlinarith [hSquare, hProduct]

theorem level13_equal_step_witness :
    2 * Real.sqrt 1270389 < Real.sqrt 1 + Real.sqrt 5090142 := by
  apply sqrt_counts_convex <;> norm_num

theorem level202_equal_step_witness :
    2 * Real.sqrt 1523685 < Real.sqrt 1 + Real.sqrt 6107011 := by
  apply sqrt_counts_convex <;> norm_num

/-- A constant positive area-per-origin assigns the square-root counts to
the three normalized waist radii up to a common positive scale. -/
theorem convex_proxy_excludes_equal_steps {a b c start step scale : ℝ}
    (hStart : 0 ≤ start) (hStep : 0 < step) (hScale : 0 < scale)
    (hProxy : 2 * Real.sqrt b < Real.sqrt a + Real.sqrt c)
    (first : Real.tanh start = scale * Real.sqrt a)
    (second : Real.tanh (start + step) = scale * Real.sqrt b)
    (third : Real.tanh (start + step + step) = scale * Real.sqrt c) : False := by
  have hCurve := waist_radius_strictly_concave_at_equal_steps hStart hStep
  rw [first, second, third] at hCurve
  nlinarith [mul_lt_mul_of_pos_left hProxy hScale]

/-- With freely assigned clock readings, every increasing sequence of
proxy areas below a supplied horizon can match that horizon exactly. -/
theorem assigned_clock_fits_waist {horizon area : ℝ}
    (horizonPos : 0 < horizon) (areaNonneg : 0 ≤ area) (belowHorizon : area < horizon) :
    horizon * Real.tanh (Real.artanh (Real.sqrt (area / horizon))) ^ 2 = area := by
  have fractionNonneg := div_nonneg areaNonneg horizonPos.le
  have radialBound : Real.sqrt (area / horizon) < 1 := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt fractionNonneg ((div_lt_one horizonPos).mpr belowHorizon)
  have domain : Real.sqrt (area / horizon) ∈ Set.Ioo (-1 : ℝ) 1 :=
    ⟨lt_of_lt_of_le (by norm_num) (Real.sqrt_nonneg _), radialBound⟩
  rw [Real.tanh_artanh domain, Real.sq_sqrt fractionNonneg]
  field_simp

theorem assigned_clock_preserves_waist_order {horizon first second : ℝ}
    (horizonPos : 0 < horizon) (firstNonneg : 0 ≤ first)
    (ordered : first < second) (belowHorizon : second < horizon) :
    Real.artanh (Real.sqrt (first / horizon)) < Real.artanh (Real.sqrt (second / horizon)) := by
  apply Real.artanh_lt_artanh
  · exact lt_of_lt_of_le (by norm_num) (Real.sqrt_nonneg _)
  · rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (div_nonneg (firstNonneg.trans ordered.le) horizonPos.le)
      ((div_lt_one horizonPos).mpr belowHorizon)
  · exact Real.sqrt_lt_sqrt (div_nonneg firstNonneg horizonPos.le)
      (div_lt_div_of_pos_right ordered horizonPos)

end OPH.ReciprocalSeam.WaistSeries
