import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite test of a central area contribution. Inputs are first
variations on a single fixed cut. No geometric identification is assumed. -/
namespace ReciprocalSeam.SectorTest

/-- A stationary upper bound is impossible with a frozen centre
if the algebra entropy change already exceeds the error allowance. -/
theorem frozen (s z e : ℝ) (source : e < s) (fixed : z = 0) :
    ¬ s + z ≤ e := by
  intro h
  linarith

/-- A variable edge term has to fall by at least the source margin.
Here s includes any change in the Shannon entropy of the sector label. -/
theorem needed_drop (s k z e : ℝ) (source : k ≤ s) (ceiling : s + z ≤ e) :
    k - e ≤ -z := by linarith

/-- Sector weights (1/2+ct, 1/2-ct). A shift in weights can move the
edge contribution without changing the conditional field family. -/
theorem two_sector (s c l₀ l₁ : ℝ) :
    s + c*l₀ + (-c)*l₁ = s - c*(l₁-l₀) := by ring

/-- For an untagged sign-symmetric coherent pulse the two measured
contrasts bound the decrease of any compatible central reading.
x and w are the bounds on the contrasts, r is the two-quantum coefficient. -/
theorem pulse_bound (d f x w r ν z : ℝ)
    (hr : 0 ≤ r) (hν : 0 ≤ ν) (diag : -x ≤ d) (pair : -w ≤ f)
    (pulse : z = ν*(d+r*f)) : -z ≤ ν*(x+r*w) := by
  have h : -(d+r*f) ≤ x+r*w := by
    linarith [mul_le_mul_of_nonneg_left pair hr]
  rw [pulse, ← mul_neg]
  exact mul_le_mul_of_nonneg_left h hν

assert_no_sorry frozen
assert_no_sorry needed_drop
assert_no_sorry two_sector
assert_no_sorry pulse_bound

end ReciprocalSeam.SectorTest
