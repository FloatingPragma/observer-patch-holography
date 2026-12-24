import Std

/-! Polynomial identities for the Gaussian calculation in CLOCK.md.
The integration, noise assumptions and probability inequalities are
separate. -/
namespace Spindle.ExposureNoise
open Lean.Grind

variable {F : Type} [CommRing F]

/-- At the proposed ratio, the weighted determinant of the means is zero.
The powers of the response and noise scales have already been applied. -/
theorem cancel (g d e r s : F) :
    (g*r*d)*(s*e) - (g*e)*(s*r*d) = 0 := by grind

/-- Twice the logarithm of the electric integrand, multiplied by the
new precision 1 + 2u. Complete the square in each electric reading x. -/
theorem square (x a z t u : F) :
    (1+2*u) * (2*t*x*z - 2*u*x*x - (x-a)*(x-a)) =
    -((1+2*u)*x-(a+t*z))*((1+2*u)*x-(a+t*z)) +
      (a+t*z)*(a+t*z) - (1+2*u)*a*a := by grind

/-- The remaining force square drops out when t² = 2u(1+2u). -/
theorem remove (a z t u : F) (stake : t*t = 2*u*(1+2*u)) :
    (a+t*z)*(a+t*z) - (1+2*u)*a*a - 2*u*(1+2*u)*z*z =
    2*t*a*z - 2*u*a*a := by grind

/-- After integration the exponent has the sign of a negative sum
of two squares times the deficits of the variance bounds. -/
theorem deficit (a b p q t u : F) (stake : t*t = 2*u*(1+2*u)) :
    t*t*(p*a*a+q*b*b)-2*u*(1+2*u)*(a*a+b*b) =
    -(t*t)*((1-p)*a*a+(1-q)*b*b) := by grind

/-- Difference of the quadratic log factor from the chord between
its values at the endpoints. -/
theorem chord (a b c lo hi x : F) :
    (hi-lo)*(a+b*x+c*x*x) -
    ((hi-x)*(a+b*lo+c*lo*lo)+(x-lo)*(a+b*hi+c*hi*hi)) =
    -c*(hi-lo)*(x-lo)*(hi-x) := by grind

end Spindle.ExposureNoise
