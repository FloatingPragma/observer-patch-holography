import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
The two late responses at B and D and the two early responses from C
give four reciprocal comparisons. Times are on the proposed common
scale. Each distance is shared by its two directions. No restriction
on the station offsets or on the individual increments is needed.
-/

namespace Thread.Latency

/-- Lower bound on the largest absolute error of eight directed times. -/
theorem directional
    (a15 a16 a174 b2 b17 b188 c3 c16 d2 d17 d188 : ℝ)
    (ab ad bc cd ε upper : ℝ)
    (fromAB : |b188 - a174 - ab| ≤ ε)
    (fromBA : |a15 - b2 - ab| ≤ ε)
    (fromAD : |d188 - a174 - ad| ≤ ε)
    (fromDA : |a16 - d2 - ad| ≤ ε)
    (fromCB : |b17 - c3 - bc| ≤ ε)
    (fromBC : |c16 - b2 - bc| ≤ ε)
    (fromCD : |d17 - c3 - cd| ≤ ε)
    (fromDC : |c16 - d2 - cd| ≤ ε)
    (relative : (d188 - d17) - (b188 - b17) ≤ upper) :
    (a16 - a15 - upper) / 8 ≤ ε := by
  rw [abs_le] at fromAB fromBA fromAD fromDA fromCB fromBC fromCD fromDC
  linarith

assert_no_sorry directional

end Thread.Latency
