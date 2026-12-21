import Std

/-! Algebra of the comparison at two stations. The statements concern
the affine means and errors after scaling. The Gaussian calibration,
independence and integration of the added noise are separate assumptions
and arguments in the measurement plan. -/
namespace Spindle.RelayExposure
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Reflection in (a,b), before dividing both outputs by a²+b². -/
def first (a b x y : F) := (a*a-b*b)*x + (2*a*b)*y
def second (a b x y : F) := (2*a*b)*x - (a*a-b*b)*y

/-- The transformation preserves both mean directions for arbitrary
real gains after division, whenever the denominator is nonzero. -/
theorem fixed (a b g : F) :
    first a b (g*a) (g*b) = (a*a+b*b)*(g*a) ∧
    second a b (g*a) (g*b) = (a*a+b*b)*(g*b) := by
  unfold first second
  grind

/-- Scalar covariance within a column is preserved by the reflection. -/
theorem isometry (a b x y z w : F) :
    first a b x y * first a b z w + second a b x y * second a b z w =
    (a*a+b*b)*(a*a+b*b)*(x*z+y*w) := by
  unfold first second
  grind

/-- The determinant reverses sign. -/
theorem flip (a b x y z w : F) :
    first a b x y * second a b z w - second a b x y * first a b z w =
    -((a*a+b*b)*(a*a+b*b)*(x*w-y*z)) := by
  unfold first second
  grind

/-- The determinant is affine in the second meter's two added errors. -/
theorem addNoise (x y z w r s : F) :
    x*(w+s)-y*(z+r) = (x*w-y*z)+(x*s-y*r) := by grind

/-- A common exposure factor is essential. Two unconstrained factors
give a nonzero determinant of the means whenever the product permits. -/
theorem independentGains (x y g h : F) :
    (g*x)*y-(h*y)*x = (g-h)*(x*y) := by grind

/-- Two gains linked by a candidate relative exposure cancel in the
determinant of the means including the station-dependent noise scaling. -/
theorem commonGain (d e s t a b g : F) :
    (s*(g*(a*d)))*(t*(b*e))-(t*(g*(b*e)))*(s*(a*d)) = 0 := by grind

end Spindle.RelayExposure
