import Init

/-!
Scalar checks for the fivefold contact and the separate motion and work readers.
The matrix and occupied-subset arguments are in the companion proofs.
-/
namespace ReciprocalSeam.TurnPairs
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Every eigenvalue of the real part of an odd fifth root obeys this polynomial. -/
theorem five (x : F) :
    16*x^5-20*x^3+5*x+1 = (x+1)*(4*x^2-2*x-1)^2 := by grind

/-- Two consecutive integer links close the field when the lower crosses. -/
theorem cable (a b : F) (h : a+b = -3) :
    (a+3)^2+(b+3)^2 = a^2+b^2 := by
  calc
    _ = a^2+b^2+6*(a+b)+18 := by grind
    _ = _ := by rw [h]; grind

/-- Three directed differences including the scalar part and the three spin parts. -/
theorem pitch (a b c x y z : F)
    (hx : x^2 = a*(2-a)) (hy : y^2 = b*(2-b)) (hz : z^2 = c*(2-c)) :
    (a+b+c)^2+x^2+y^2+z^2 = 2*(a+b+c+a*b+a*c+b*c) := by
  rw [hx, hy, hz]
  grind

/-- The measured rates involve differences from the rest price. -/
theorem fit (a b i j m s : F)
    (ha : (a+m)^2 = m^2+s*i) (hb : (b+m)^2 = m^2+s*j) :
    2*m*(j*a-i*b) = i*b^2-j*a^2 := by
  calc
    _ = i*b^2-j*a^2 + j*((a+m)^2-(m^2+s*i)) - i*((b+m)^2-(m^2+s*j)) := by grind
    _ = _ := by rw [ha, hb]; grind

/-- Include the coupling expectation before detaching the apparatus. -/
theorem cost (p d g a b e : F)
    (h : d = d*(1-p)+e*p+g*(a-b)) : (e-d)*p = g*(b-a) := by grind

/-- A common potential on all charged ports cancels from the neutral promotion. -/
theorem offset (m z : F) : (m+z) - (-m+z) = 2*m := by grind

end ReciprocalSeam.TurnPairs
