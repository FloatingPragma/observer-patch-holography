import Init

/-!
Scalar identities for signed overlaps, stationary reports and propagation.
The incidence class and the spectral separation are separate premises.
-/

namespace ReciprocalSeam.Guide.Bearings

open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- At one shared node the three edge signs occur twice.
At a triangle each difference has opposite ends. -/
theorem distinguish (x y z a b c : F) :
    (x*y*a)*(y*z*a)*(z*x*a) = (x*y*z)^2*a^3 ∧
    (x*y*a)*(-y*z*b)*(-z*(-x)*c) = -(x*y*z)^2*a*b*c := by
  constructor <;> grind

/-- Two incident stop means give a cosine record. A stationary
component drops out of the signed second difference. -/
theorem average (x y z t : F) (next : z = 2*t*y-x) :
    (y+z)+(x+y) = 2*(1+t)*y := by grind

/-- A sum of gradients vanishes around a closed triangle.
In contrast, an eigenmode with a nonzero node value has a
nonzero circulation at that node when the eigenvalue is positive. -/
theorem closed (a b c : F) : a-b+(b-c)+(c-a) = 0 := by grind

/-- Invariance of signed volume under the linear operation
that adds the same multiple of one coordinate to another. -/
def det (a b c d e f g h i : F) :=
  a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)

theorem shear (a b c d e f g h i r : F) :
    det (a+r*b) b c (d+r*e) e f (g+r*h) h i =
    det a b c d e f g h i := by
  unfold det
  grind

/-- At an enclosed point, the four subvolumes add to the
oriented volume of a tetrahedron. -/
theorem subdivision (a b c d e f g h i x y z : F) :
    det (a-x) (b-y) (c-z) (d-x) (e-y) (f-z) (g-x) (h-y) (i-z) +
    det x y z d e f g h i + det a b c x y z g h i +
    det a b c d e f x y z = det a b c d e f g h i := by
  unfold det
  grind

end
end ReciprocalSeam.Guide.Bearings
