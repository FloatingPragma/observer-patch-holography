import Mathlib.Tactic

namespace ReceiptTime

/-- On a consecutive-receipt return, waiting before issue consumes part of
the calibrated interval. The outbound and return legs each span the range. -/
theorem round_trip_range (c t wait elapsed r : ℝ) (speed : 0 ≤ c)
    (waiting : 0 ≤ wait) (clock : wait + elapsed = t)
    (route : 2*r ≤ c*elapsed) : r ≤ c*t/2 := by
  have h := mul_le_mul_of_nonneg_left (show elapsed ≤ t by linarith) speed
  linarith

/-- Two nested pairs of exact receipt events, in observer 0's time unit.
The first pair of peer gaps totals less than one local unit; the later
peer gap contains two local units. Therefore its duration exceeds four
times the earlier mean peer gap in this one reference clock. -/
theorem relative_gap_change (a b d e f g tick : ℝ)
    (ordered1 : a < b) (ordered2 : d < e) (ordered3 : f < g)
    (outer : e-a = tick) (inner : f-e = 2*tick) :
    4*((d-b)/2) < g-d := by linarith

end ReceiptTime
