import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Scalar steps of the mediated price comparison on six isolated bridges. -/
namespace ReciprocalSeam.OW23.Mediation

open Real

/-- At a fixed spectator address the work contrast vanishes on every
cut where at most one of the two charged transfers changes the reading. -/
theorem disjoint (e a b : ℝ) (hab : a*b = 0) :
    ((e+a+b)^2 - (e+a)^2) - ((e+b)^2 - e^2) = 0 := by
  linarith

/-- The marked and unmarked comparisons pay the same two sharp prices.
Only a difference of probabilities can mediate a mean price. -/
theorem payment (x y p q : ℝ) :
    ((1-q)*x + q*y) - ((1-p)*x + p*y) = (q-p)*(y-x) := by ring

/-- The quarter turn on the strict column changes the charge probability.
x+i y is the ratio of amplitudes after the first free interval. -/
theorem switched (x y : ℝ) (h : x^2+y^2=1) :
    ((-1+x-y)^2 + (1+x+y)^2)/8 = (1+y)/2 := by
  linarith

/-- Squared length of the two signed price differences. Rotating both
quadratures by a common phase does not change it. -/
theorem price (u v t : ℝ) (h : u^2+v^2=1) :
    ((u*cos (2*t) + v*sin (2*t) - u)/2)^2 +
    ((v*cos (2*t) - u*sin (2*t) - v)/2)^2 = sin t ^ 2 := by
  have hrot : (u*cos (2*t) + v*sin (2*t))^2 +
      (v*cos (2*t) - u*sin (2*t))^2 = 1 := by
    calc
      _ = (u^2+v^2)*(sin (2*t)^2+cos (2*t)^2) := by ring
      _ = 1 := by rw [h,sin_sq_add_cos_sq,one_mul]
  have hproj : u*(u*cos (2*t) + v*sin (2*t)) +
      v*(v*cos (2*t) - u*sin (2*t)) = 1-2*sin t ^ 2 := by
    calc
      _ = (u^2+v^2)*cos (2*t) := by ring
      _ = _ := by rw [h,one_mul,cos_two_mul]; linarith [sin_sq_add_cos_sq t]
  linarith

/-- Averaging the two orientations doubles the angle in the difference. -/
theorem both_sides (a b c : ℝ) :
    ((b-a)/2 + (c-b)/2)/2 = (c-a)/4 := by ring

/-- XX + YZ + ZY cannot exceed one on product Bloch vectors.
The same holds for convex mixtures by linearity. -/
theorem separate (x y z r s t : ℝ) (a : x^2+y^2+z^2 ≤ 1) (b : r^2+s^2+t^2 ≤ 1) :
    x*r + y*t + z*s ≤ 1 := by
  linarith [sq_nonneg (x-r),sq_nonneg (y-t),sq_nonneg (z-s)]

end ReciprocalSeam.OW23.Mediation
