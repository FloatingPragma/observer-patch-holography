import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.ObserverMetric

/-- At three fixed sites an affine lapse in the measured radial argument gives
a held relative clock reading. Its offset, slope and common normalization cancel. -/
theorem third_station (A B s n h : ℝ)
    (sender : A + B*s ≠ 0) (separated : n-s ≠ 0) :
    (A+B*h)/(A+B*s)-1 =
      ((h-s)/(n-s))*((A+B*n)/(A+B*s)-1) := by
  field_simp [sender, separated]
  ring

/-- The stereographic radial cosine fixes the holding weight without
subtracting two numerical cosines which are nearly one. -/
theorem stable_weight (k s n h : ℝ) (hs : 1+k*s ≠ 0)
    (hn : 1+k*n ≠ 0) (hh : 1+k*h ≠ 0) :
    (((1-k*h)/(1+k*h)-(1-k*s)/(1+k*s))*(n-s)*(1+k*h))
    = (((1-k*n)/(1+k*n)-(1-k*s)/(1+k*s))*(h-s)*(1+k*n)) := by
  field_simp [hs, hn, hh]
  ring

assert_no_sorry third_station
assert_no_sorry stable_weight

end OPH.ReciprocalSeam.ObserverMetric
