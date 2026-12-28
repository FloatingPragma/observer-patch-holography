import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.ThreeObserverTiming

/-- A fixed directed transfer table makes a sum of three first-arrival
differences equal to the difference in the two corrected itinerary totals.
Every observer may choose its own launch date on the proposed chart. -/
theorem cycle {sa sb sd : ℝ} (ab ba ad da bd db : ℝ) :
    ((sb+ba)-(sd+da)) + ((sd+db)-(sa+ab)) + ((sa+ad)-(sb+bd)) =
    (ad+db+ba)-(ab+bd+da) := by
  linarith

/-- Equal arrival events at A and strict local order at the other
receivers predict a positive gap. Relaying the questions in those two
orders produced a negative gap at A. With instantaneous turnarounds
on the chosen clocks this excludes any fixed directed table. -/
theorem directed_exclusion {b d fast slow : ℝ}
    (hb : 0 < b) (hd : 0 < d) (arrival : fast < slow)
    (fixed : fast-slow = b+d) : False := by
  linarith

/-- The two loops and the first-arrival survey would require this much
extra wait in the slower itinerary, in the same comparison units. -/
theorem required_wait {shortWait longWait : ℝ}
    (h : (5-shortWait) - (11-longWait) = 4) : longWait-shortWait=10 := by
  linarith

/-- Three first arrivals share one event. For a fixed transfer duration
with errors at most e at each end of a launch train, the first and last
emission dates must be separated by at most twice that error. -/
theorem coalesced {s₁ s₃ received cost e : ℝ}
    (first : received-(s₁+cost) ≤ e)
    (last : (s₃+cost)-received ≤ e) : s₃-s₁ ≤ 2*e := by
  linarith

end OPH.ThreeObserverTiming
