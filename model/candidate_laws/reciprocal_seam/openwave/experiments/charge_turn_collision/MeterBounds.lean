import Mathlib.Tactic

namespace ReciprocalSeam.MeterBounds

/-- The material contact mean and stock count add for the separated sites.
A nonzero, independently read electric cross term fixes the electric gain of
any exactly additive linear combination of these three meters. -/
theorem electric_gain_of_additivity (a b c m₁ m₂ u₁ u₂ cross : ℝ)
    (positive : 0 < cross)
    (agrees : a*(m₁+m₂) + b*(u₁+u₂+cross) + 2*c =
        (a*m₁+b*u₁+c) + (a*m₂+b*u₂+c)) : b = 0 := by
  have hz : b * cross = 0 := by linear_combination agrees
  exact (mul_eq_zero.mp hz).resolve_right (ne_of_gt positive)

/-- In thirds of a charge the prepared seam reads 3k - 1/2. Clearing
writes three thirds on that seam, with every other seam unchanged. -/
theorem clearing_field_change (k : ℝ) :
    ((3*k-1/2+3)^2 - (3*k-1/2)^2)/18 = k+1/3 := by ring

/-- At either incident circulation, half of the sharp outcomes clear the
charge deviations and half leave the field unchanged. The ensemble mean
avoids selecting a branch or discarding a collar coin. -/
theorem mean_field_change (k : ℝ) : (1/2 : ℝ)*(k+1/3) + 1/2*0 = k/2 + 1/6 := by ring

/-- The matter ledger and initial store reading are the same on both arms.
If one store closes the balance, its range must cover the field difference.
Only bounds on the two means are needed; any distribution on [lo,hi] has them. -/
theorem required_store_span (k common left right lo hi : ℝ)
    (minus : common = left + (-k/2 + 1/6))
    (plus : common = right + (k/2 + 1/6))
    (lower : lo ≤ right) (upper : left ≤ hi) : k ≤ hi-lo := by
  linarith

theorem four_units_cannot_cover_five (common left right lo hi : ℝ)
    (minus : common = left + (-5/2 + 1/6))
    (plus : common = right + (5/2 + 1/6))
    (lower : lo ≤ right) (upper : left ≤ hi) (span : hi-lo ≤ 4) : False := by
  linarith [required_store_span 5 common left right lo hi minus plus lower upper]

end ReciprocalSeam.MeterBounds
