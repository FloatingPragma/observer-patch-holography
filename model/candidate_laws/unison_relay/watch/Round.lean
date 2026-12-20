import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Conditional optical budget. Distances are in home 1 wall periods.
The launch and reply are two separate interventions in the controlled
histories. The hypotheses below must connect them to the same cone.
-/
namespace UnisonRelay.Watch.Round

/-- A pair of reversed lag-three and lag-one tests. The offsets at the
two detector pairs need not match. Common additive latency cancels. -/
theorem lag_difference {far near latency a b : ℝ}
    (f : 2 + a < far + latency) (f' : 2 - a < far + latency)
    (n : near + latency ≤ 1 + b) (n' : near + latency ≤ 1 - b) :
    1 < far - near := by linarith

/-- The two angular inequalities are the chords from zero of an
increasing concave radial travel time, at 60, 116 and 144 degrees. -/
theorem angular {far near d : ℝ} (lag : 1 < far - near)
    (short : 60 * far ≤ 144 * near)
    (opposite : 116 * far ≤ 144 * d) :
    58/21 < d+d := by linarith

/-- Allow any phase at the remote receiver. The clock budget uses only
the sender's first and third closes. -/
theorem extra_time {d start stop atRemote send back : ℝ}
    (cross : 58/21 < d+d)
    (first : start ≤ send) (outgoing : send+d ≤ atRemote)
    (incoming : atRemote+d ≤ back) (last : back ≤ stop) :
    16/21 < (stop-start) - 2 := by linarith

assert_no_sorry lag_difference
assert_no_sorry angular
assert_no_sorry extra_time

end UnisonRelay.Watch.Round
