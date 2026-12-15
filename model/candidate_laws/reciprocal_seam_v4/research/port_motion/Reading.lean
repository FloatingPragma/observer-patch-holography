import Init

/-!
Scalar identities used in the charged-port comparison.
The graph, source factorization and statistical assumptions are separate.
-/
namespace ReciprocalSeam.PortMotion
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Every realization adds at most one stock. The added matrix has zero determinant. -/
theorem one_more (a b c d x y z w : F) (one : x*w = y*z) :
    (a+x)*(d+w)-(b+y)*(c+z) = a*d-b*c + a*w+d*x-b*z-c*y := by grind

/-- Subtracting the determinant of the mean increment restores the affine formula. -/
theorem mixture (a b c d x y z w : F) :
    (a+x)*(d+w)-(b+y)*(c+z)-(x*w-y*z) = a*d-b*c + a*w+d*x-b*z-c*y := by grind

/-- The anticommutator fixes the coherent sum for two projected direction filters. -/
theorem order (xy yx dot v : F) (law : 9*(xy+yx) = 2*dot*v) :
    81*(xy+yx)^2 = 4*dot^2*v^2 := by grind

/-- The common gain survives the change of visibility in the off-diagonal entry. -/
theorem visibility (g z t c click overlap : F) (rate : 2*click = 1-overlap) :
    g*(1-c*overlap)+9*z*t = g*(1-c+2*c*click)+9*z*t := by grind

/-- Characteristic equation of the compressed two-seat contact. -/
theorem roots (g d x m : F) (eq : (2*m-2*g-d)^2 = d^2+4*x^2) :
    4*((g-m)*(g+d-m)-x^2) = 0 := by grind

/-- The mirrored contact gives both signs of the moving frequency. -/
theorem travel (m k x y : F) :
    m*(m*x+k*y)+k*(k*x-m*y) = (m^2+k^2)*x := by grind

/-- Filter branch energy after splitting the drive equally between active and idle. -/
theorem echo_bill (eBefore eAfter drive kept lost : F)
    (split : 2*drive = eAfter-eBefore)
    (complete : 2*(kept+lost) = eBefore+eAfter) :
    2*(eBefore+drive) = 2*(kept+lost) := by grind

/-- In the echoed reference the mean one-count price is half a tip increment. -/
theorem two_counts (price delta freq : F) (signal : freq = 2*price-delta) :
    freq + delta = 2*price := by grind

/-- The two sources together are insensitive to opposite permanent offsets. -/
theorem neutral (l r q eta : F) : (l+q*eta)+(r-q*eta) = l+r := by grind

end ReciprocalSeam.PortMotion
