import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeRefresh

theorem conjugate_rung_mean (lo mid hi gap : ℝ)
    (conjugate : lo = hi) (normalized : lo + mid + hi = 1) :
    gap * mid + 2 * gap * hi = gap := by
  have h : mid + 2 * hi = 1 := by linarith
  calc
    gap * mid + 2 * gap * hi = gap * (mid + 2 * hi) := by ring
    _ = gap := by rw [h, mul_one]

/-- Gaining energy at both measured endpoints requires a debit elsewhere
whenever the measured endpoints and reserve exhaust the energy ledger. -/
theorem endpoint_gain_requires_debit (left right debit : ℝ)
    (conserved : debit = left + right) (left_gain : 0 < left) (right_gain : 0 < right) :
    0 < debit := by linarith

/-- The tied refresh copy loses a positive fraction of a return whenever
two different work records have strictly positive weight. -/
theorem copied_refresh_return (p q r : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hr : 0 ≤ r) (normalized : p + q + r = 1) :
    p^2 + q^2 + r^2 < 1 := by
  have eq : 1 = (p + q + r)^2 := by rw [normalized]; norm_num
  nlinarith [mul_pos hp hq, mul_nonneg hp.le hr, mul_nonneg hq.le hr]

end OPH.MamenasVisser.NativeRefresh
