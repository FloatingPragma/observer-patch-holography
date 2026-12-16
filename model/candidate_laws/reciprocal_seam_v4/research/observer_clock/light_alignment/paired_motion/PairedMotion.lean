import Init

/-!
Scalar identities for the two-mark comparison. The registration,
meeting protocol, ground-column bounds and measurement errors are
checked separately in the executable and its derivation.
-/
namespace ReciprocalSeam.Guide.PairedMotion
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Mean of the two squared planar readings gives the three-axis form. -/
theorem lengths (x y z : F) :
    (x^2 + (y-z)^2) + (x^2 + (y+z)^2) = 2*(x^2+y^2+z^2) := by grind

/-- Two local phases with denominators cleared. -/
theorem echo (x y z u v w : F) :
    2*u*x + (v-w)*(y-z) + (v+w)*(y+z) = 2*(u*x+v*y+w*z) := by grind

/-- Complete axes for the single and paired moves. Four times the
quadratic form, with X already multiplied by the square root of three. -/
theorem star (x y z a b : F) :
    2*a*((y+z)^2+(y-z)^2) +
    2*b*((x+y)^2+(x-y)^2+(x+z)^2+(x-z)^2+(2*y)^2+(2*z)^2) =
    8*b*x^2 + 4*(a+3*b)*(y^2+z^2) := by grind

/-- The neutral reference exceeds charge coherence by a square per link. -/
theorem lost (u v x : F) :
    (u^2+v^2)*x^2 - 2*u*v*x^2 = ((u-v)*x)^2 := by grind

/-- Ground transformation for amplitude ratios a,b and a positive witness z,w. -/
theorem floor (a b z w : F) :
    (a*z-b*w)^2 - (z-w)*(a^2*z-b^2*w) = z*w*(a-b)^2 := by grind

/-- The three row sums in the running neutral measurement. -/
theorem moments (x y u v : F) :
    (x-u)*(y-v) = x*y + u*v - x*v - y*u := by grind

/-- Neutral pair purchases alone are insensitive to opposite additions. -/
theorem offset (a b d : F) :
    (a+d)+(b-d) = a+b := by grind

/-- Cross-multiplied end errors at the best scalar. -/
theorem equalError (a b : F) :
    (a+b)-2*a = 2*b-(a+b) := by grind

end

/-- A common addition to two independent copies is detectable if the
single-line uncertainty is less than half an increment. -/
theorem purchase (lo hi increment : Int) (small : 2*(hi-lo) < increment) :
    2*hi+increment < 2*(lo+increment) := by omega

end ReciprocalSeam.Guide.PairedMotion
