import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CutFlight

/-- Negative exchange on a pilot pair removes twice its even part.
Take real and imaginary parts after linear propagation to the home. -/
theorem tag (x y a b : ℝ) :
    (a*x+b*y)-(a*(-y)+b*(-x))=(a+b)*(x+y) := by ring

/-- The averages include appointments where neither tap is reached. -/
theorem appointment (n f p : ℝ) (ok : 0<n) : n*(f-(f-2*p/n))/2=p := by
  field_simp
  ring

/-- The positive root R is the modulus of the signed spatial ratio
at imaginary argument i q. -/
theorem root (q R : ℝ) (h : q*(R^2+1)=2*R*(q^2-q+1)) :
    q*(1-R)^2=2*R*(1-q)^2 := by
  linear_combination h

/-- After cancelling (1-q)^2, the squared secant tends to two.
The implication here is on the positive limiting branch. -/
theorem slope (s : ℝ) (p : 0≤s) (h : s^2=2) (r : ℝ) (hr : 0≤r) (k : r^2=2) :
    s=r := by
  nlinarith

/-- Convolution adds centroids wherever the total responses are nonzero.
These variables are zeroth and first moments of two real readings. -/
theorem centroid (a b x y : ℝ) (p : a≠0) (q : b≠0) :
    (x*b+a*y)/(a*b)=x/a+y/b := by
  field_simp

/-- Two distinct home measurements on a line select one sign. -/
theorem bearing (d x : ℝ) (hd : 0<d) (hx : 0<x) :
    (d-x)^2 < (d+x)^2 := by
  nlinarith [mul_pos hd hx]

/-- Separate the change of timing marker at fixed shape from the
shape error at the original remote detector. -/
theorem timing (r i t s : ℝ) : r-s*t=(r-i)+(i-s*t) := by ring

assert_no_sorry tag
assert_no_sorry appointment
assert_no_sorry root
assert_no_sorry slope
assert_no_sorry centroid
assert_no_sorry bearing
assert_no_sorry timing
end ReciprocalSeamV4.CutFlight
