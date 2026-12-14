import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Two tests of a proposed stress reading. The first assumes the same compact
variation in three enclosing balls. The second takes the independently
bounded sign of the work sum on the donor visit as a hypothesis.
-/

namespace ReciprocalSeam.SourceTests

/-- A signed compact kernel cannot have a positive interior peak. Neither
    coefficient is assumed positive. -/
theorem no_positive_peak (a b c x y z m i : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (hx : a*x = m*a^2-i) (hy : b*y = m*b^2-i) (hz : c*z = m*c^2-i)
    (pos : 0 < y) (left : x ≤ y) (right : z ≤ y) : False := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have eq : (c^2-b^2)*(a*x) + (b^2-a^2)*(c*z) = (c^2-a^2)*(b*y) := by
    rw [hx, hy, hz]
    ring
  have p := mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ hb.le hbc.le 2))
    (mul_nonneg ha.le (sub_nonneg.mpr left))
  have q := mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ ha.le hab.le 2))
    (mul_nonneg hc.le (sub_nonneg.mpr right))
  have r := mul_pos (mul_pos (sub_pos.mpr hab) (sub_pos.mpr hbc))
    (mul_pos (sub_pos.mpr (hab.trans hbc)) pos)
  linarith only [eq,p,q,r]

/-- Giving more weight to the two equal outer prices cannot cancel a
    positive switching sum at the all-donor endpoint. -/
theorem positive_switch {ι : Type*} [Fintype ι] (a c : ι → ℝ)
    (b u : ℝ) (hb : 0 ≤ b) (hu : u ≤ 1)
    (endpoint : 0 < ∑ k, (c k - a k) * Real.exp (-b * c k)) :
    0 < ∑ k, (c k - a k) * Real.exp (-b * ((1-u)*a k + u*c k)) := by
  apply lt_of_lt_of_le endpoint
  apply Finset.sum_le_sum
  intro k _
  have w := mul_nonneg hb (sub_nonneg.mpr hu)
  rcases le_total (a k) (c k) with h | h
  · apply mul_le_mul_of_nonneg_left _ (sub_nonneg.mpr h)
    apply Real.exp_le_exp.mpr
    linarith only [mul_nonneg w (sub_nonneg.mpr h)]
  · apply mul_le_mul_of_nonpos_left _ (sub_nonpos.mpr h)
    apply Real.exp_le_exp.mpr
    linarith only [mul_nonneg w (sub_nonneg.mpr h)]

assert_no_sorry no_positive_peak
assert_no_sorry positive_switch

/-- A positive contribution to a cap secant lies between the amounts
    enclosed by its two closed caps. Use the same calibration for both. -/
theorem shell_bounds {ι : Type*} [Fintype ι] (w u : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (x y : ℝ) (h : x < y) :
    let inside := fun z => ∑ i, if u i ≤ z then w i else 0
    let cap := fun z => ∑ i, w i * max (z - u i) 0
    inside x * (y - x) ≤ cap y - cap x ∧
    cap y - cap x ≤ inside y * (y - x) := by
  dsimp only
  rw [← Finset.sum_sub_distrib, Finset.sum_mul, Finset.sum_mul]
  have term (i : ι) :
      (if u i ≤ x then w i else 0) * (y - x) ≤
        w i * max (y - u i) 0 - w i * max (x - u i) 0 ∧
      w i * max (y - u i) 0 - w i * max (x - u i) 0 ≤
        (if u i ≤ y then w i else 0) * (y - x) := by
    by_cases a : u i ≤ x
    · have b := a.trans h.le
      rw [if_pos a, if_pos b, max_eq_left (sub_nonneg.mpr a),
        max_eq_left (sub_nonneg.mpr b), ← mul_sub, sub_sub_sub_cancel_right]
      exact ⟨le_rfl, le_rfl⟩
    · have ax := le_of_not_ge a
      rw [if_neg a, max_eq_right (sub_nonpos.mpr ax), mul_zero, sub_zero, zero_mul]
      by_cases b : u i ≤ y
      · rw [if_pos b, max_eq_left (sub_nonneg.mpr b)]
        exact ⟨mul_nonneg (hw i) (sub_nonneg.mpr b),
          mul_le_mul_of_nonneg_left (sub_le_sub_left ax y) (hw i)⟩
      · rw [if_neg b, max_eq_right (sub_nonpos.mpr (le_of_not_ge b)), mul_zero, zero_mul]
        exact ⟨le_rfl, le_rfl⟩
  exact ⟨Finset.sum_le_sum fun i _ => (term i).1,
    Finset.sum_le_sum fun i _ => (term i).2⟩

assert_no_sorry shell_bounds

end ReciprocalSeam.SourceTests
