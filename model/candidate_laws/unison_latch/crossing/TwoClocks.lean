import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Two opposite journeys on one static clock calibration

The two wall stations have the same period, used as the unit, and arbitrary
offsets x and y. The hands travel in opposite directions during that period.
The readings t and u are interpreted as proper durations. The two leg
inequalities require independent geometric input. They hold, for example,
when L bounds both spatial path lengths from below and N bounds the lapse
from above in a static metric with zero shift. A nonnegative spherical mass
allows the Euclidean chord in areal coordinates as such a lower bound.

These scalar implications assume the clock and distance identifications.
The compactness comparison additionally assumes the stated lapse bound.
-/

namespace UnisonLatch.TwoClocks

/-- Add the two duration and length vectors before eliminating the offsets.
The same chord bound L is used in both directions. -/
theorem offset_free {x y t u L N : ℝ} (hn : 0 ≤ N)
    (ha : 0 ≤ 1 + y - x) (hb : 0 ≤ 1 + x - y)
    (ab : t^2 + L^2 ≤ (N * (1 + y - x))^2)
    (ba : u^2 + L^2 ≤ (N * (1 + x - y))^2) :
    ((t + u) / 2)^2 + L^2 ≤ N^2 := by
  let a := N * (1 + y - x)
  let b := N * (1 + x - y)
  have pa : 0 ≤ a := mul_nonneg hn ha
  have pb : 0 ≤ b := mul_nonneg hn hb
  have sum : a + b = 2 * N := by
    dsimp [a, b]
    ring
  change t^2 + L^2 ≤ a^2 at ab
  change u^2 + L^2 ≤ b^2 at ba
  have prod := mul_le_mul ab ba (add_nonneg (sq_nonneg u) (sq_nonneg L)) (sq_nonneg a)
  have square : (t*u + L^2)^2 ≤ (a*b)^2 := by
    nlinarith only [prod, sq_nonneg ((t-u)*L)]
  have cross : t*u + L^2 ≤ a*b := le_of_sq_le_sq square (mul_nonneg pa pb)
  have whole : (t+u)^2 + (2*L)^2 ≤ (a+b)^2 := by
    nlinarith only [ab, ba, cross]
  rw [sum] at whole
  nlinarith only [whole]

/-- A lower bound on the average recorded duration suffices. -/
theorem measured {t u L N d : ℝ}
    (bound : ((t + u) / 2)^2 + L^2 ≤ N^2)
    (hd : 0 ≤ d) (readings : d ≤ (t + u) / 2) :
    d^2 + L^2 ≤ N^2 := by
  nlinarith only [bound, pow_le_pow_left₀ hd readings 2]

/-- Any claimed peak lapse must cover the combined length and time budget. -/
theorem peak {d L N n : ℝ} (hn : 0 ≤ N)
    (bound : d^2 + L^2 ≤ N^2) (required : n^2 ≤ d^2 + L^2) :
    n ≤ N := le_of_sq_le_sq (required.trans bound) hn

/-- At fixed unit lapse, a loss of at most ε on average limits the chord. -/
theorem flat {t u L ε : ℝ}
    (bound : ((t + u) / 2)^2 + L^2 ≤ (1:ℝ)^2)
    (loss : ε ≤ 1) (readings : 1 - ε ≤ (t + u) / 2) :
    L^2 ≤ 2*ε - ε^2 := by
  nlinarith only [measured bound (sub_nonneg.mpr loss) readings]

/-- With radial lapse control, a positive squared budget gives a lower
bound on the compactness C. No equation of state is inferred. -/
theorem compactness {d L N C : ℝ} (bound : d^2 + L^2 ≤ N^2)
    (positive : 0 < d^2 + L^2)
    (hc : C ≤ 1) (radial : (1-C)*N^2 ≤ 1) :
    1 - 1 / (d^2 + L^2) ≤ C := by
  have reduced := (mul_le_mul_of_nonneg_left bound (sub_nonneg.mpr hc)).trans radial
  exact sub_le_comm.mp ((le_div_iff₀ positive).mpr reduced)

assert_no_sorry offset_free
assert_no_sorry measured
assert_no_sorry peak
assert_no_sorry flat
assert_no_sorry compactness

end UnisonLatch.TwoClocks
