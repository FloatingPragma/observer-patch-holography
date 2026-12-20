import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# Reciprocal travel and a measured clock threshold

All durations are fractions of one origin period. The identification of a
travelling hand with a proper clock, the calibrated response inequality
on the chosen branch and the metric travel bounds are hypotheses.
The inequalities below concern the shorter of the two coordinate trips.
-/

namespace UnisonLatch.ReciprocalClock

/-- Opposing offsets cancel in the sum. Either direction may be shorter. -/
theorem shorter_trip {x y : ℝ} (total : x + y = 2) : x ≤ 1 ∨ y ≤ 1 := by
  by_cases h : x ≤ 1
  · exact Or.inl h
  · exact Or.inr (by linarith)

/-- A two-bin allowance plus the numerical tolerance bounds the clock loss. -/
theorem duration_lower {t p p₀ : ℝ}
    (reading : p - p₀ ≤ 2 * (1 / 2^22) + 2 / 10^9)
    (response : 0.07 * (1 - t) ≤ p - p₀) :
    0.99999 ≤ t := by
  norm_num at reading
  linarith

/-- Exact agreement gives a full period on the branch capped at one. -/
theorem duration_exact {t p p₀ : ℝ} (cap : t ≤ 1)
    (reading : p = p₀) (response : 0.07 * (1 - t) ≤ p - p₀) :
    t = 1 := by
  linarith

theorem squared_slack {t : ℝ} (clock : 0.99999 ≤ t) :
    1 - t^2 ≤ 0.00002 := by
  nlinarith [sq_nonneg (t - 1)]

/-- For a physical distance take L nonnegative. The bound also covers
the magnitude of a signed displacement. -/
theorem range_bound {L t : ℝ} (clock : 0.99999 ≤ t)
    (travel : t^2 + L^2 ≤ 1) :
    L < 0.00448 := by
  by_contra! h
  nlinarith [squared_slack clock, sq_nonneg (L - 0.00448)]

theorem range_exact {L t : ℝ} (clock : t = 1) (travel : t^2 + L^2 ≤ 1) :
    L = 0 := by
  rw [clock] at travel
  nlinarith [sq_nonneg L]

/-- The nonnegative factor J and the integrated travel bound must come
from the proposed variable-scale geometry. -/
theorem variable_scale {D J t : ℝ} (hJ : 0 ≤ J) (clock : 0.99999 ≤ t)
    (travel : D^2 ≤ J * (1 - t^2)) :
    D^2 ≤ 0.00002 * J := by
  exact travel.trans ((mul_le_mul_of_nonneg_left (squared_slack clock) hJ).trans_eq
    (mul_comm J 0.00002))

assert_no_sorry shorter_trip
assert_no_sorry duration_lower
assert_no_sorry duration_exact
assert_no_sorry squared_slack
assert_no_sorry range_bound
assert_no_sorry range_exact
assert_no_sorry variable_scale

end UnisonLatch.ReciprocalClock


namespace UnisonLatch.ReciprocalClock

-- Reach at two ordered layers depends on directions only through their
-- separation. Times here are labels, with no global ordering assumed.
theorem forced_extra {D I C : Type}
    (R : I → D → I → D → Prop) (sep : D → D → C)
    (trans : ∀ {i j k x y z}, R i x j y → R j y k z → R i x k z)
    (station : ∀ i j x, R i x j x ∨ R j x i x)
    (rot : ∀ {i j x y u v}, sep x y = sep u v → R i x j y → R i u j v)
    {a b c d e f u v : D} {ta tb tc td te tf : I}
    (ab : R ta a tb b) (bc : R tb b tc c)
    (cd : R tc c td d) (de : R td d te e)
    (left : sep a b = sep a u) (left' : sep b c = sep u f)
    (right : sep c d = sep f v) (right' : sep d e = sep v e) :
    R ta a tf f ∨ R tf f te e := by
  rcases station tc tf f with h | h
  · exact Or.inl (trans (trans (rot left ab) (rot left' bc)) h)
  · exact Or.inr (trans h (trans (rot right cd) (rot right' de)))

assert_no_sorry forced_extra
end UnisonLatch.ReciprocalClock
