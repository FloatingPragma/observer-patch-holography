import Init

/-!
Scalar consequences of the occupied-sector, motion, and source measurements.
The finite matrix hypotheses are checked by the executable replays.
-/
namespace ReciprocalSeam.SourceMotion
open Lean.Grind
variable {F : Type} [CommRing F]

theorem squared (m u v x y : F) :
    m*(m*x+u*y)+u*(v*x-m*y) = (m^2+u*v)*x ∧
    v*(m*x+u*y)-m*(v*x-m*y) = (m^2+u*v)*y := by
  constructor <;> grind

theorem twoSpeeds (m g e f : F)
    (ha : e^2=m^2+2*g^2) (hb : f^2=m^2+4*g^2) :
    2*e^2-f^2=m^2 ∧ f^2-e^2=2*g^2 := by
  constructor <;> grind

theorem recoil (m g a b : F)
    (ha : (m+a)^2=m^2+2*g^2) (hb : (m+b)^2=m^2+4*g^2) :
    (4*a-2*b)*m=b^2-2*a^2 := by grind

theorem switched (m p left right : F)
    (balanced : left-right+m*(1-2*p)=m) :
    left-right=2*m*p := by grind

theorem fringe (r s u v x y : F) :
    (r*x+s*y)*(r*x*u^2+s*y*v^2)-(r*x*u+s*y*v)^2 =
      r*s*x*y*(u-v)^2 := by grind

theorem odd (m d a b : F) :
    (m+d)*a+(m-d)*b = m*(a+b)+d*(a-b) := by grind

theorem route (n k : F) :
    9*k + (9*(n-k)+14) = 9*n+14 := by grind

theorem crossing (a b c d : F) :
    (a+c)*(b+d)-(a+c)*b-a*(b+d)+a*b = c*d := by grind

end ReciprocalSeam.SourceMotion
