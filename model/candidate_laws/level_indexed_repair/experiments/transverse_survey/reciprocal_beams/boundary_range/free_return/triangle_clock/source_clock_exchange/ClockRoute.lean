import Mathlib.Tactic

namespace OPH.SourceClockRoute

/-- Durations are in the units of the enclosing observer. Two causal chains
join that observer to the face before and after its triangular tour. -/
theorem enclosing_route (r p before tour after budget : ℝ)
    (outward : r ≤ before) (triangle : p ≤ tour) (inward : r ≤ after)
    (elapsed : before + tour + after ≤ budget) : 2 * r + p ≤ budget := by
  linarith

/-- A nested group of 23 target gaps in one caller gap and a second group
of two in one in the reverse direction. Each stamp has a width of w in
its own credit units, with unknown affine units and origins. -/
theorem width_floor (w t u : ℝ) (hw : 0 ≤ w) (ht : 0 < t) (hu : 0 < u)
    (first : (23 - w) * u ≤ (1 + w) * t)
    (second : (2 - w) * t ≤ (1 + w) * u) : (5:ℝ)/3 ≤ w := by
  by_contra! h
  have hx : 0 ≤ (2 - w) * t := by nlinarith [mul_pos (show 0 < 2-w by linarith) ht]
  have hy : 0 ≤ (1 + w) * t := mul_nonneg (by linarith) ht.le
  have product := mul_le_mul first second hx hy
  have normalized : (23 - w) * (2 - w) ≤ (1+w)^2 := by
    apply le_of_mul_le_mul_right ?_ (show 0 < t*u by positivity)
    calc
      (23 - w) * (2 - w) * (t*u) = ((23 - w)*u)*((2-w)*t) := by ring
      _ ≤ ((1+w)*t)*((1+w)*u) := product
      _ = (1+w)^2*(t*u) := by ring
  nlinarith

/-- In a single flight the two enclosures both have two nested gaps in one. -/
theorem same_grant_width (w t u : ℝ) (positive : 0 < t + u)
    (first : (2 - w) * u ≤ (1+w)*t)
    (second : (2 - w) * t ≤ (1+w)*u) : (1:ℝ)/2 ≤ w := by
  by_contra! h
  nlinarith [mul_pos (show 0 < 1-2*w by linarith) positive]

end OPH.SourceClockRoute
