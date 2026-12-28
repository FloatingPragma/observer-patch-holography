import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
# What two responsive switches imply for an integer counter

The four arguments are the measured readings on one face of a settings cube.
The other switches are fixed throughout this face. The observed interval of
width one and the response to both single switches exclude exact addition.
-/

namespace OPH.CutVariance

theorem two_responsive_corners
    (low bothOff first second bothOn : ℤ)
    (h0 : low ≤ bothOff ∧ bothOff ≤ low + 1)
    (h1 : low ≤ first ∧ first ≤ low + 1)
    (h2 : low ≤ second ∧ second ≤ low + 1)
    (h3 : low ≤ bothOn ∧ bothOn ≤ low + 1)
    (responsiveFirst : first ≠ bothOff) (responsiveSecond : second ≠ bothOff) :
    bothOn ≠ first + second - bothOff := by
  omega

/-- Each responsive fair isolated switch contributes variance 1/4.
    Any joint response in the same two consecutive integer bins has
    Bernoulli variance p(1-p), where p is the upper-bin probability. -/
theorem variance_shortfall (p : ℝ) :
    (1:ℝ)/4 ≤ ((1:ℝ)/4 + (1:ℝ)/4) - p * (1-p) := by
  nlinarith [sq_nonneg (p - 1/2)]

end OPH.CutVariance
