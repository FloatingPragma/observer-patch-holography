import Init

/-!
Scalar parts of the two impulse measurements and the rate exclusion.
The position registration, transport operators and clock hypotheses are in BOUNDS.md.
-/
namespace ReciprocalSeam.Guide.Impulse
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- On one real component of a transported pair the two address
weights minus the odd sign contribution give the curvature. -/
theorem current (a b x y g : F) :
    g*(y-x)^2*(a^2+b^2-(a-b)^2) = 2*g*(y-x)^2*a*b := by grind

/-- Opposite quarter turns on the second arm read the imaginary
part of its overlap with the first. -/
theorem oppositeCuts (a b c d : F) :
    ((a-d)^2+(b+c)^2)-((a+d)^2+(b-c)^2) = -4*(a*d-b*c) := by grind

/-- The diagonal of the comparison stays signed when the
off-diagonal coefficient is bounded by its magnitude. -/
theorem negativeLink (w a b : F) :
    -w*(a+b)^2 = w*(a-b)^2 - 2*w*(a^2+b^2) := by grind

/-- Scaling all the hopping rates preserves the static and field terms.
This identity lifts a bound for one rate to every slower rate. -/
theorem rescale (r k v t credit cost : F) :
    r*k - cost*(v+r*t-credit) =
    r*(k-cost*(v+t-credit))+(1-r)*cost*(credit-v) := by grind

/-- A positive comparison column gives an edge square after
clearing its two denominators. -/
theorem rowSquare (x y a b : F) :
    a*b*(x-y)^2 - b*(a-b)*x^2 - a*(b-a)*y^2 = (b*x-a*y)^2 := by grind

end

/-- The current and the work register are separated even allowing
the measured pulse trace to round down. Use thousandths for each. -/
theorem excluded (energy response pulse : Nat)
    (work : energy ≤ 218) (upper : response ≤ 11383)
    (calibration : 3491 ≤ pulse) : energy*response < 1000*pulse := by
  have bound := Nat.mul_le_mul work upper
  omega

end ReciprocalSeam.Guide.Impulse
