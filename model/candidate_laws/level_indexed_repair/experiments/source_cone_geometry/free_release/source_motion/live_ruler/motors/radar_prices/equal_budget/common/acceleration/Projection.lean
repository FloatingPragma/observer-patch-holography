import Mathlib.Tactic

namespace SourceProjection

/-- Y is the common middle receipt. On a fixed axis the two signed displacements
are -a and b. No equality of the two positive durations is assumed. -/
theorem projected_rate_bound (a b u v : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : 0 < u) (hv : 0 < v) :
    2 * (Real.sqrt a + Real.sqrt b)^2 / (u + v)^2 ≤
      2 * (a / u + b / v) / (u + v) := by
  have h : 0 ≤ (Real.sqrt a * v - Real.sqrt b * u)^2 := sq_nonneg _
  have key : (Real.sqrt a + Real.sqrt b)^2 * (u*v) ≤
        (a*v+b*u)*(u+v) := by
    calc
      (Real.sqrt a + Real.sqrt b)^2 * (u*v) ≤
          ((Real.sqrt a)^2*v + (Real.sqrt b)^2*u)*(u+v) := by nlinarith only [h]
      _ = _ := by rw [Real.sq_sqrt ha, Real.sq_sqrt hb]
  have hp : 0 < u+v := by positivity
  have huv : 0 < u*v := mul_pos hu hv
  have bound : (Real.sqrt a + Real.sqrt b)^2 ≤ (a/u + b/v)*(u+v) := by
    apply (le_of_mul_le_mul_right _ huv)
    calc
      (Real.sqrt a + Real.sqrt b)^2 * (u*v) ≤ (a*v+b*u)*(u+v) := key
      _ = (a/u+b/v)*(u+v)*(u*v) := by field_simp
  apply (div_le_div_iff₀ (sq_pos_of_pos hp) hp).mpr
  nlinarith only [mul_le_mul_of_nonneg_right bound (le_of_lt hp)]

end SourceProjection
