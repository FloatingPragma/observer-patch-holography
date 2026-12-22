import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
# A measured return at one home

The positions, the interpretation of the slots as a bounded local
interval and the visibility hypothesis are inputs. No equality of
offsets or contact delays between trials occurs in this arithmetic.
-/

namespace UnisonRelay.Latency.Path

/-- Each pair of reciprocal pulses can have its own offset.
The delays here are the directional averages within each pair. -/
theorem radar {far near lf ln a b : ℝ}
    (f : 2 + a < far + lf) (f' : 2 - a < far + lf)
    (n : near + ln ≤ 1 + b) (n' : near + ln ≤ 1 - b) :
    1 < far - near + (lf - ln) := by linarith

/-- The third transfer is across seam 24 and the sixth across seam 12.
This uses only the triangle inequality for the three measured stations. -/
theorem one_window {far near across delta : ℝ}
    (lag : 1 < far - near + delta)
    (triangle : far ≤ near + across)
    (window : across ≤ 1) :
    0 < delta := by linarith

/-- Source 12 and source 24 have arbitrary additive biases x and y.
The receivers 20 and 28 have arbitrary biases u and v. The first
two transfers take positive time before the reading at 24. -/
theorem crossing {a b c d x y u v D paid tail : ℝ}
    (aa : a + x + u ≤ 2) (ab : 2 < b + x + v)
    (ba : 2 < c + y + u) (bb : d + y + v ≤ 1)
    (tri20 : c ≤ D + a) (tri28 : b ≤ D + d)
    (start : 0 < paid) (motion : D ≤ tail)
    (window : paid + tail ≤ 1) :
    1/2 < D ∧ D < 1 := by
  constructor <;> linarith

/-- The five travel times concern one double. Each angular gap
covers at least one third of the radar angular difference. -/
theorem five_legs {a b c d e t r delta : ℝ}
    (lag : 1 < r + delta)
    (one : r ≤ 3*a) (two : r ≤ 3*b) (three : r ≤ 3*c)
    (four : r ≤ 3*d) (five : r ≤ 3*e)
    (travel : a+b+c+d+e ≤ t) :
    5 < 3*t + 5*delta := by linarith

theorem unit_window {t delta : ℝ}
    (limit : 5 < 3*t + 5*delta) (window : t ≤ 1) :
    2/5 < delta := by linarith

theorem same_delay {t : ℝ} (limit : 5 < 3*t + 5*(0:ℝ)) :
    5/3 < t := by linarith

/-- For 5 to 13 and back, localization at both closes can
supply an angular bound with no assumption on individual slots. -/
theorem two_closes {out back r delta : ℝ}
    (lag : 1 < r + delta)
    (one : r ≤ out) (two : r ≤ back) (travel : out + back ≤ 2) :
    0 < delta := by linarith

assert_no_sorry radar
assert_no_sorry one_window
assert_no_sorry crossing
assert_no_sorry five_legs
assert_no_sorry unit_window
assert_no_sorry same_delay
assert_no_sorry two_closes

end UnisonRelay.Latency.Path
