import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity

/-! Exact restrictions on stationary fields and retained polarizations.
    All applications to physical clocks and radii require the stated calibrations. -/
namespace ScreenPopulation

/-- Signed incident fields. Unused contacts receive zero. -/
theorem local_gauss (x y z q : ℝ) (gauss : x + y + z = q) :
    q^2 ≤ 3 * (x^2 + y^2 + z^2) := by
  rw [← gauss]
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

/-- An isolated collection of nonoverlapping signed stars has total
    squared charge 6k. Both endpoints count each seam. -/
theorem star_budget (k fields incident total budget : ℝ)
    (gaussSum : total ≤ 3 * incident)
    (inventory : total = 6 * k) (shared : incident = 2 * fields)
    (paid : fields / 108 ≤ budget) : k ≤ 108 * budget := by
  linarith

/-- No common additive interpretation if a horizon bit costs less
    than the minimum static phase on a positive collection of stars. -/
theorem incompatible (k budget price : ℝ) (positive : 0 < k)
    (thermal : budget = k * price) (cold : 108 * price < 1)
    (electric : k ≤ 108 * budget) : False := by
  rw [thermal] at electric
  nlinarith [mul_lt_mul_of_pos_left cold positive]

/-- Fixed linear receiver on a translated harmonic ray. Summing
    consecutive radial readings telescopes, including nonmonotone arms. -/
theorem two_intervals (a b x y z u v w : ℝ) :
    (a*(x-y)+b*(u-v))+(a*(y-z)+b*(v-w)) = a*(x-z)+b*(u-w) := by
  ring

/-- A bound on the mean integrated response using the same retained
    detector on both endpoints. The endpoint products may be correlated. -/
theorem octave (p q k rms : ℝ) (first : p ≤ k * rms) (last : -q ≤ k * rms) :
    p-q ≤ 2*k*rms := by linarith

/-- A resolved line and its polarity reverse can have different
    readings despite identical even moments of the source. -/
theorem opposite_price (a b t : ℝ) :
    ((1+t)*a+(1-t)*b)/2 - ((1-t)*a+(1+t)*b)/2 = t*(a-b) := by ring

end ScreenPopulation
