import Mathlib.Tactic

namespace OPH.FundedSourceContrast

/-- At fixed source marginals the two joint-occupancy changes determine
the four probabilities seen on the annular arm. The logarithmic scores
refer to this particular saturated source reference. -/
theorem matched_modular_response (c13 c12 : ℝ) :
    (Real.log 4 * c13 - Real.log 8 * c12 - Real.log (8/3) * c13
      + Real.log 4 * c12 =
      Real.log (3/2) * c13 - Real.log 2 * c12) ∧
    (Real.log 4 * c13 - Real.log (4/3) * c13 = Real.log 3 * c13) := by
  have l4 : Real.log 4 = 2 * Real.log 2 := by
    convert Real.log_pow (2 : ℝ) 2 using 1
    norm_num
  have l8 : Real.log 8 = 3 * Real.log 2 := by
    convert Real.log_pow (2 : ℝ) 3 using 1
    norm_num
  rw [Real.log_div (by norm_num : (8 : ℝ) ≠ 0) (by norm_num : (3 : ℝ) ≠ 0),
      Real.log_div (by norm_num : (3 : ℝ) ≠ 0) (by norm_num : (2 : ℝ) ≠ 0),
      Real.log_div (by norm_num : (4 : ℝ) ≠ 0) (by norm_num : (3 : ℝ) ≠ 0),
      l4, l8]
  constructor <;> ring

/-- A source contrast with measured shape derivatives (a₃,v₃) can be
compared with two zero-entropy controls. The combination cancels both
the boundary gain and an arbitrary first-order volume correction. -/
theorem cancel_area_volume (h η β a₁ a₂ a₃ v₁ v₂ v₃ x y : ℝ)
    (area : a₃ + x*a₁ + y*a₂ = 0) (volume : v₃ + x*v₁ + y*v₂ = 0) :
    (h + η*a₃ - β*v₃) + x*(η*a₁-β*v₁) + y*(η*a₂-β*v₂) = h := by
  linear_combination η * area - β * volume

/-- A quantitative refutation permits bounded errors on all three
reported first-law residuals, even with gains fitted separately by arm. -/
theorem residual_budget (h f g j x y ε : ℝ)
    (combo : f + x*g + y*j = h)
    (hf : |f| ≤ ε) (hg : |g| ≤ ε) (hj : |j| ≤ ε) :
    |h| ≤ (1+ |x|+ |y|)*ε := by
  calc
    |h| = |f + x*g + y*j| := by rw [combo]
    _ ≤ |f + x*g| + |y*j| := abs_add_le _ _
    _ ≤ (|f| + |x*g|) + |y*j| := by linarith [abs_add_le f (x*g)]
    _ = |f| + |x| * |g| + |y| * |j| := by rw [abs_mul, abs_mul]
    _ ≤ ε + |x| * ε + |y| * ε := by
      gcongr
    _ = (1+ |x|+ |y|)*ε := by ring

end OPH.FundedSourceContrast
